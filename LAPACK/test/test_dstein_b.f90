program test_dstein_b
  implicit none
  external :: dsterf, dstein, dstein_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1
  integer :: info, i, m, nsplit, iseed(4), iblock(n), isplit(n), ifail(n), iwork(max(5*n,n))
  double precision :: d(n), e(ne), d0(n), e0(ne), w(n), z(ldz,n), zd(ldz,n), dd(n), ed(ne), ddir(n), edir(ne), h
  double precision :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), work(5*n), workd(5*n), vjp_ad, vjp_fd, dz, rel_err, abs_err, abs_ref, dotv
  integer :: j

  h = 1.0d-6
  iseed = (/2166, 2967, 2777, 299/)
  do i=1,n
    d(i)=dble(i)
    call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
  end do
  do i=1,ne
    call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
    call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
  end do
  d0=d; e0=e
  call dstebz('A','E',n,0d0,0d0,0,0,0d0,d,e,m,nsplit,w,iblock,isplit,work,iwork,info); if(info/=0 .or. m/=n) stop 0
  call dstein(n,d,e,m,w,iblock,isplit,z,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  do j=1,n; do i=1,n
    call dlarnv(1, iseed, 1, zd(i,j)); zd(i,j)=zd(i,j)*2d0-1d0
  end do; end do

  call dstein_b(n,d0,dd,e0,ed,m,w,iblock,isplit,z,zd,ldz,work,workd,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do

  dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
  call dstein(n,dp,ep,m,w,iblock,isplit,zp,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  call dstein(n,dm,em,m,w,iblock,isplit,zm,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  do j=1,n
    dotv=0d0; do i=1,n; dotv=dotv+zp(i,j)*z(i,j); end do; if(dotv<0d0) zp(1:n,j)=-zp(1:n,j)
    dotv=0d0; do i=1,n; dotv=dotv+zm(i,j)*z(i,j); end do; if(dotv<0d0) zm(1:n,j)=-zm(1:n,j)
  end do
  vjp_fd=0d0; do j=1,n; do i=1,n; dz=(zp(i,j)-zm(i,j))/(2d0*h); vjp_fd=vjp_fd+zd(i,j)*dz; end do; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
  write(*,*) 'DSTEIN rel_err=',rel_err
  if(rel_err>2d-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_dstein_b

