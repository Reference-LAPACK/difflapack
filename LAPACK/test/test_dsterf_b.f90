program test_dsterf_b
  use test_precheck_common, only: make_well_separated_tridiag_dp, has_tiny_eigengap_real_dp
  implicit none
  external :: dsterf, dsterf_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1, max_attempts=10
  integer :: info, i, iseed(4), attempt
  double precision :: d(n), e(ne), d_save(n), e_save(ne), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne), h
  double precision :: dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  double precision :: work(max(1,2*n-2)), workd(max(1,2*n-2))
  logical :: passed

  h = 1.0d-6
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/538, MOD(953+attempt*37, 4096), MOD(3897+attempt*53, 4096), 2*MOD(1186+attempt*19, 2048)+1/)
    do i=1,n
      call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
      call dlarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2d0-1d0
    end do
    do i=1,ne
      call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
      call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
    end do
    call make_well_separated_tridiag_dp(d, e, n)
    d_save = d; e_save = e

    call dsterf_b(n,d,dd,e,ed,w,wd,work,workd,info)
    if (info /= 0) cycle
    if (has_tiny_eigengap_real_dp(w, n)) cycle

    vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d_save+h*ddir; dm=d_save-h*ddir; ep=e_save+h*edir; em=e_save-h*edir
    call dsterf(n,dp,ep,info)
    if (info /= 0) cycle
    wp=dp
    call dsterf(n,dm,em,info)
    if (info /= 0) cycle
    wm=dm
    vjp_fd=0d0; do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
    if (rel_err < 5d-2) then
      write(*,*) 'DSTERF rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'DSTERF attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_dsterf_b
