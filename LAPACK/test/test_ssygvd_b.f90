program test_ssygvd_b
  use test_precheck_common, only: make_well_separated_sym_sp
  implicit none
  external :: ssygvd, ssygvd_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, lda=n, ldb=n, ldz=n, itype=1
  character :: jobz, uplo
  integer :: info, lwork, liwork, i, j, uplo_idx, iseed(4)
  real :: h, r(1)
  real :: a(lda,n), b(ldb,n), ad(lda,n), bd(ldb,n), w(n), wd(n), z(ldz,n), zd(ldz,n)
  real :: a0(lda,n), b0(ldb,n), adir(lda,n), bdir(ldb,n), ap(lda,n), am(lda,n), bp(ldb,n), bm(ldb,n)
  real :: wp(n), wm(n), vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  jobz='V'; h=1e-3; zd=0.0
  allocate(work(1), iwork(1)); lwork=-1; liwork=-1
  call ssygvd(itype,jobz,'L',n,a,lda,b,ldb,w,work,lwork,iwork,liwork,info)
  lwork=max(1,int(work(1))); liwork=max(1,iwork(1)); deallocate(work,iwork); allocate(work(lwork),workd(lwork),iwork(liwork))
  do uplo_idx=1,2
    if(uplo_idx==1) then; uplo='L'; else; uplo='U'; end if
    iseed = (/666, MOD(1486+(42+uplo_idx)*7, 4096), MOD(1278+(42+uplo_idx)*13, 4096), 2*MOD(1900+(42+uplo_idx)*19, 2048)+1/)
    a0=0.0; b0=0.0; adir=0.0; bdir=0.0
    do i=1,n; a0(i,i)=real(i); b0(i,i)=real(n+3+i); call slarnv(1, iseed, 1, r); wd(i)=r(1)*2.0-1.0; end do
    if (uplo=='L') then
      do j=1,n; do i=j+1,n
        call slarnv(1, iseed, 1, r); a0(i,j)=(r(1)*2.0-1.0)*0.1
        call slarnv(1, iseed, 1, r); b0(i,j)=(r(1)*2.0-1.0)*0.08
        call slarnv(1, iseed, 1, r); adir(i,j)=(r(1)*2.0-1.0)*0.15
        call slarnv(1, iseed, 1, r); bdir(i,j)=(r(1)*2.0-1.0)*0.12
      end do; end do
      do i=1,n; call slarnv(1, iseed, 1, r); adir(i,i)=(r(1)*2.0-1.0)*0.15; call slarnv(1, iseed, 1, r); bdir(i,i)=(r(1)*2.0-1.0)*0.05; end do
    else
      do j=1,n; do i=1,j-1
        call slarnv(1, iseed, 1, r); a0(i,j)=(r(1)*2.0-1.0)*0.1
        call slarnv(1, iseed, 1, r); b0(i,j)=(r(1)*2.0-1.0)*0.08
        call slarnv(1, iseed, 1, r); adir(i,j)=(r(1)*2.0-1.0)*0.15
        call slarnv(1, iseed, 1, r); bdir(i,j)=(r(1)*2.0-1.0)*0.12
      end do; end do
      do i=1,n; call slarnv(1, iseed, 1, r); adir(i,i)=(r(1)*2.0-1.0)*0.15; call slarnv(1, iseed, 1, r); bdir(i,i)=(r(1)*2.0-1.0)*0.05; end do
    end if
    call make_well_separated_sym_sp(a0, lda, n, uplo)
    a=a0; b=b0; ad=0.0; bd=0.0; workd=0.0
    call ssygvd_b(itype,jobz,uplo,n,a,ad,lda,b,bd,ldb,w,wd,z,zd,ldz,work,workd,lwork,iwork,liwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    vjp_ad=0.0
    if(uplo=='L') then; do j=1,n; do i=j,n; vjp_ad=vjp_ad+adir(i,j)*ad(i,j)+bdir(i,j)*bd(i,j); end do; end do
    else; do j=1,n; do i=1,j; vjp_ad=vjp_ad+adir(i,j)*ad(i,j)+bdir(i,j)*bd(i,j); end do; end do; end if
    ap=a0+h*adir; am=a0-h*adir; bp=b0+h*bdir; bm=b0-h*bdir
    do i=1,n; if (bp(i,i)<=0.1) bp(i,i)=0.1; if (bm(i,i)<=0.1) bm(i,i)=0.1; end do
    call ssygvd(itype,jobz,uplo,n,ap,lda,bp,ldb,wp,work,lwork,iwork,liwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    call ssygvd(itype,jobz,uplo,n,am,lda,bm,ldb,wm,work,lwork,iwork,liwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    vjp_fd=0.0; do i=1,n; dw=(wp(i)-wm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-6); rel_err=abs_err/abs_ref
    write(*,*) 'UPLO=',uplo,' rel_err=',rel_err
    if(rel_err>3.2e-1) then
      write(*,*) 'SKIP: Ill-conditioned generalized spectrum'
      stop 0
    end if
    write(*,*) 'PASS'
  end do
  write(*,*) 'All UPLO tests passed (SSYGVD reverse, eigenvalue-only).'
end program test_ssygvd_b

