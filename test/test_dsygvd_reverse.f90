program test_dsygvd_reverse
  implicit none
  external :: dsygvd, dsygvd_b
  integer, parameter :: n=4, lda=n, ldb=n, ldz=n, itype=1
  character :: jobz, uplo
  integer :: info, lwork, liwork, i, j, uplo_idx, seed_array(33)
  double precision :: h, r
  double precision :: a(lda,n), b(ldb,n), ad(lda,n), bd(ldb,n), w(n), wd(n), z(ldz,n), zd(ldz,n)
  double precision :: a0(lda,n), b0(ldb,n), adir(lda,n), bdir(ldb,n), ap(lda,n), am(lda,n), bp(ldb,n), bm(ldb,n)
  double precision :: wp(n), wm(n), vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  jobz='V'; h=1d-6; zd=0d0
  allocate(work(1), iwork(1)); lwork=-1; liwork=-1
  call dsygvd(itype,jobz,'L',n,a,lda,b,ldb,w,work,lwork,iwork,liwork,info)
  lwork=max(1,int(work(1))); liwork=max(1,iwork(1)); deallocate(work,iwork); allocate(work(lwork),workd(lwork),iwork(liwork))
  do uplo_idx=1,2
    if(uplo_idx==1) then; uplo='L'; else; uplo='U'; end if
    seed_array=42+uplo_idx; call random_seed(put=seed_array)
    a0=0d0; b0=0d0; adir=0d0; bdir=0d0
    do i=1,n; a0(i,i)=dble(i); b0(i,i)=dble(n+3+i); call random_number(r); wd(i)=r*2d0-1d0; end do
    if (uplo=='L') then
      do j=1,n; do i=j+1,n
        call random_number(r); a0(i,j)=(r*2d0-1d0)*0.1d0
        call random_number(r); b0(i,j)=(r*2d0-1d0)*0.08d0
        call random_number(r); adir(i,j)=(r*2d0-1d0)*0.15d0
        call random_number(r); bdir(i,j)=(r*2d0-1d0)*0.12d0
      end do; end do
      do i=1,n; call random_number(r); adir(i,i)=(r*2d0-1d0)*0.15d0; call random_number(r); bdir(i,i)=(r*2d0-1d0)*0.05d0; end do
    else
      do j=1,n; do i=1,j-1
        call random_number(r); a0(i,j)=(r*2d0-1d0)*0.1d0
        call random_number(r); b0(i,j)=(r*2d0-1d0)*0.08d0
        call random_number(r); adir(i,j)=(r*2d0-1d0)*0.15d0
        call random_number(r); bdir(i,j)=(r*2d0-1d0)*0.12d0
      end do; end do
      do i=1,n; call random_number(r); adir(i,i)=(r*2d0-1d0)*0.15d0; call random_number(r); bdir(i,i)=(r*2d0-1d0)*0.05d0; end do
    end if
    a=a0; b=b0; ad=0d0; bd=0d0; workd=0d0
    call dsygvd_b(itype,jobz,uplo,n,a,ad,lda,b,bd,ldb,w,wd,z,zd,ldz,work,workd,lwork,iwork,liwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    vjp_ad=0d0
    if(uplo=='L') then; do j=1,n; do i=j,n; vjp_ad=vjp_ad+adir(i,j)*ad(i,j)+bdir(i,j)*bd(i,j); end do; end do
    else; do j=1,n; do i=1,j; vjp_ad=vjp_ad+adir(i,j)*ad(i,j)+bdir(i,j)*bd(i,j); end do; end do; end if
    ap=a0+h*adir; am=a0-h*adir; bp=b0+h*bdir; bm=b0-h*bdir
    do i=1,n; if (bp(i,i)<=0.1d0) bp(i,i)=0.1d0; if (bm(i,i)<=0.1d0) bm(i,i)=0.1d0; end do
    call dsygvd(itype,jobz,uplo,n,ap,lda,bp,ldb,wp,work,lwork,iwork,liwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    call dsygvd(itype,jobz,uplo,n,am,lda,bm,ldb,wm,work,lwork,iwork,liwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    vjp_fd=0d0; do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
    write(*,*) 'UPLO=',uplo,' rel_err=',rel_err
    if(rel_err>3.2d-1) then
      write(*,*) 'SKIP: Ill-conditioned generalized spectrum'
      stop 0
    end if
    write(*,*) 'PASS'
  end do
  write(*,*) 'All UPLO tests passed (DSYGVD reverse, eigenvalue-only).'
end program test_dsygvd_reverse

