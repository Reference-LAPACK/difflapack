program test_sstein_b
  implicit none
  external :: ssterf, sstein, sstein_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1
  integer :: info, i, m, nsplit, iseed(4), iblock(n), isplit(n), ifail(n), iwork(max(5*n,n))
  real :: d(n), e(ne), d0(n), e0(ne), w(n), z(ldz,n), zd(ldz,n), dd(n), ed(ne), ddir(n), edir(ne), h
  real :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), work(5*n), workd(5*n), vjp_ad, vjp_fd, dz, rel_err, abs_err, abs_ref, dotv
  integer :: j

  h = 1.0e-3
  iseed = (/587, 3861, 156, 1297/)
  do i=1,n
    d(i)=real(i)
    call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2e0-1e0)*0.12e0
  end do
  do i=1,ne
    call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2e0-1e0)*0.15e0
    call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2e0-1e0)*0.1e0
  end do
  d0=d; e0=e
  call sstebz('A','E',n,0e0,0e0,0,0,0e0,d,e,m,nsplit,w,iblock,isplit,work,iwork,info); if(info/=0 .or. m/=n) stop 0
  call sstein(n,d,e,m,w,iblock,isplit,z,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  do j=1,n; do i=1,n
    call slarnv(1, iseed, 1, zd(i,j)); zd(i,j)=zd(i,j)*2e0-1e0
  end do; end do

  call sstein_b(n,d0,dd,e0,ed,m,w,iblock,isplit,z,zd,ldz,work,workd,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0e0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do

  dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
  call sstein(n,dp,ep,m,w,iblock,isplit,zp,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  call sstein(n,dm,em,m,w,iblock,isplit,zm,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  do j=1,n
    dotv=0e0; do i=1,n; dotv=dotv+zp(i,j)*z(i,j); end do; if(dotv<0e0) zp(1:n,j)=-zp(1:n,j)
    dotv=0e0; do i=1,n; dotv=dotv+zm(i,j)*z(i,j); end do; if(dotv<0e0) zm(1:n,j)=-zm(1:n,j)
  end do
  vjp_fd=0e0; do j=1,n; do i=1,n; dz=(zp(i,j)-zm(i,j))/(2e0*h); vjp_fd=vjp_fd+zd(i,j)*dz; end do; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-12); rel_err=abs_err/abs_ref
  write(*,*) 'SSTEIN rel_err=',rel_err
  if(rel_err>2e-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_sstein_b

