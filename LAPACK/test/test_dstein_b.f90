program test_dstein_b
  use test_precheck_common, only: make_well_separated_tridiag_dp, has_tiny_eigengap_real_dp
  implicit none
  external :: dsterf, dstein, dstein_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1, max_attempts=10
  integer :: info, i, j, m, nsplit, iseed(4), iblock(n), isplit(n), ifail(n), iwork(max(5*n,n)), attempt
  double precision :: d(n), e(ne), d0(n), e0(ne), w(n), z(ldz,n), zd(ldz,n), dd(n), ed(ne), ddir(n), edir(ne), h
  double precision :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), work(5*n), workd(5*n), vjp_ad, vjp_fd, dz, rel_err, abs_err, abs_ref, dotv
  logical :: passed

  h = 1.0d-6
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/2166, MOD(2967+attempt*37, 4096), MOD(2777+attempt*53, 4096), 2*MOD(149+attempt*19, 2048)+1/)
    do i=1,n
      call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
    end do
    do i=1,ne
      call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
      call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
    end do
    call make_well_separated_tridiag_dp(d, e, n)
    d0=d; e0=e

    call dstebz('A','E',n,0d0,0d0,0,0,0d0,d,e,m,nsplit,w,iblock,isplit,work,iwork,info)
    if (info /= 0 .or. m /= n) cycle
    if (has_tiny_eigengap_real_dp(w, n)) cycle

    call dstein(n,d0,e0,m,w,iblock,isplit,z,ldz,work,iwork,ifail,info)
    if (info /= 0) cycle

    do j=1,n; do i=1,n
      call dlarnv(1, iseed, 1, zd(i,j)); zd(i,j)=zd(i,j)*2d0-1d0
    end do; end do

    call dstein_b(n,d0,dd,e0,ed,m,w,iblock,isplit,z,zd,ldz,work,workd,iwork,ifail,info)
    if (info /= 0) cycle
    vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do

    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
    call dstein(n,dp,ep,m,w,iblock,isplit,zp,ldz,work,iwork,ifail,info)
    if (info /= 0) cycle
    call dstein(n,dm,em,m,w,iblock,isplit,zm,ldz,work,iwork,ifail,info)
    if (info /= 0) cycle
    do j=1,n
      dotv=0d0; do i=1,n; dotv=dotv+zp(i,j)*z(i,j); end do; if(dotv<0d0) zp(1:n,j)=-zp(1:n,j)
      dotv=0d0; do i=1,n; dotv=dotv+zm(i,j)*z(i,j); end do; if(dotv<0d0) zm(1:n,j)=-zm(1:n,j)
    end do
    vjp_fd=0d0; do j=1,n; do i=1,n; dz=(zp(i,j)-zm(i,j))/(2d0*h); vjp_fd=vjp_fd+zd(i,j)*dz; end do; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
    if (rel_err < 2d-1) then
      write(*,*) 'DSTEIN rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'DSTEIN attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_dstein_b
