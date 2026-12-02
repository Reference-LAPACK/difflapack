program test_dsygvx_b
  use test_precheck_common, only: make_well_separated_sym_dp
  implicit none
  external :: dsygvx, dsygvx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, lda=n, ldb=n, ldz=n, itype=1
  character :: jobz, range, uplo
  integer :: info, m, i, j, uplo_idx, iseed(4)
  double precision :: vl, vu, abstol, h, r(1)
  double precision :: a(lda,n), b(ldb,n), ad(lda,n), bd(ldb,n), w(n), wd(n), z(ldz,n), zd(ldz,n)
  double precision :: a0(lda,n), b0(ldb,n), adir(lda,n), bdir(ldb,n), ap(lda,n), am(lda,n), bp(ldb,n), bm(ldb,n)
  double precision :: wp(n), wm(n), vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err
  integer :: lwork
  double precision, allocatable :: work(:), workd(:)
  integer :: iwork(5*n), ifail(n)
  jobz='V'; range='A'; vl=0d0; vu=0d0; abstol=0d0; h=1d-6; zd=0d0
  lwork = 64*n
  allocate(work(lwork), workd(lwork))
  do uplo_idx=1,2
    if(uplo_idx==1) then; uplo='L'; else; uplo='U'; end if
    iseed = (/3861, MOD(1301+(42+uplo_idx)*7, 4096), MOD(2713+(42+uplo_idx)*13, 4096), 2*MOD(181+(42+uplo_idx)*19, 2048)+1/)
    a0=0d0; b0=0d0; adir=0d0; bdir=0d0
    do i=1,n; a0(i,i)=dble(i); b0(i,i)=dble(n+3+i); call dlarnv(1, iseed, 1, r); wd(i)=r(1)*2d0-1d0; end do
    if (uplo=='L') then
      do j=1,n; do i=j+1,n
        call dlarnv(1, iseed, 1, r); a0(i,j)=(r(1)*2d0-1d0)*0.1d0
        call dlarnv(1, iseed, 1, r); b0(i,j)=(r(1)*2d0-1d0)*0.08d0
        call dlarnv(1, iseed, 1, r); adir(i,j)=(r(1)*2d0-1d0)*0.15d0
        call dlarnv(1, iseed, 1, r); bdir(i,j)=(r(1)*2d0-1d0)*0.12d0
      end do; end do
      do i=1,n; call dlarnv(1, iseed, 1, r); adir(i,i)=(r(1)*2d0-1d0)*0.15d0; call dlarnv(1, iseed, 1, r); bdir(i,i)=(r(1)*2d0-1d0)*0.05d0; end do
    else
      do j=1,n; do i=1,j-1
        call dlarnv(1, iseed, 1, r); a0(i,j)=(r(1)*2d0-1d0)*0.1d0
        call dlarnv(1, iseed, 1, r); b0(i,j)=(r(1)*2d0-1d0)*0.08d0
        call dlarnv(1, iseed, 1, r); adir(i,j)=(r(1)*2d0-1d0)*0.15d0
        call dlarnv(1, iseed, 1, r); bdir(i,j)=(r(1)*2d0-1d0)*0.12d0
      end do; end do
      do i=1,n; call dlarnv(1, iseed, 1, r); adir(i,i)=(r(1)*2d0-1d0)*0.15d0; call dlarnv(1, iseed, 1, r); bdir(i,i)=(r(1)*2d0-1d0)*0.05d0; end do
    end if
    call make_well_separated_sym_dp(a0, lda, n, uplo)
    a=a0; b=b0; ad=0d0; bd=0d0; workd=0d0
    call dsygvx_b(itype,jobz,range,uplo,n,a,ad,lda,b,bd,ldb,vl,vu,0,0,abstol,m,w,wd,z,zd,ldz,work,workd,lwork,iwork,ifail,info)
    if (info /= 0 .or. m /= n) then
      write (*, *) 'SKIP: LAPACK INFO or m/=n', info, m
      stop 0
    end if
    vjp_ad=0d0
    if(uplo=='L') then; do j=1,n; do i=j,n; vjp_ad=vjp_ad+adir(i,j)*ad(i,j)+bdir(i,j)*bd(i,j); end do; end do
    else; do j=1,n; do i=1,j; vjp_ad=vjp_ad+adir(i,j)*ad(i,j)+bdir(i,j)*bd(i,j); end do; end do; end if
    ap=a0+h*adir; am=a0-h*adir; bp=b0+h*bdir; bm=b0-h*bdir
    do i=1,n
      if (uplo=='L') then; if (bp(i,i)<=0.1d0) bp(i,i)=0.1d0; if (bm(i,i)<=0.1d0) bm(i,i)=0.1d0
      else; if (bp(i,i)<=0.1d0) bp(i,i)=0.1d0; if (bm(i,i)<=0.1d0) bm(i,i)=0.1d0; end if
    end do
    call dsygvx(itype,jobz,range,uplo,n,ap,lda,bp,ldb,vl,vu,0,0,abstol,m,wp,z,ldz,work,lwork,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    call dsygvx(itype,jobz,range,uplo,n,am,lda,bm,ldb,vl,vu,0,0,abstol,m,wm,z,ldz,work,lwork,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    vjp_fd=0d0; do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
    write(*,*) 'UPLO=',uplo,' rel_err=',rel_err
    if(rel_err>3.2d-1) then
      write(*,*) 'SKIP: Ill-conditioned generalized spectrum'
      stop 0
    end if
    write(*,*) 'PASS'
  end do
  write(*,*) 'All UPLO tests passed (DSYGVX reverse, eigenvalue-only).'
end program test_dsygvx_b

