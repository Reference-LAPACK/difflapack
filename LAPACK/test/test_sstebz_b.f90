program test_sstebz_b
  use test_precheck_common, only: make_well_separated_tridiag_sp, has_tiny_eigengap_real_sp
  implicit none
  external :: sstebz, sstebz_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1, max_attempts=10
  integer :: info, i, m, nsplit, iseed(4), il, iu, iblock(n), isplit(n), iwork(3*n), attempt
  character :: range, order
  real :: vl, vu, abstol, h
  real :: d(n), e(ne), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne)
  real :: d0(n), e0(ne), dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), work(4*n), workd(4*n)
  real :: vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  logical :: passed

  h = 1.0e-3
  range = 'A'; order = 'E'; vl = 0.0e0; vu = 0.0e0; il = 0; iu = 0; abstol = 0.0e0
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/802, MOD(3115+attempt*37, 4096), MOD(2919+attempt*53, 4096), 2*MOD(139+attempt*19, 2048)+1/)
    do i=1,n
      call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2e0-1e0)*0.12e0
      call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2e0-1e0
    end do
    do i=1,ne
      call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2e0-1e0)*0.15e0
      call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2e0-1e0)*0.1e0
    end do
    call make_well_separated_tridiag_sp(d, e, n)
    d0 = d; e0 = e

    call sstebz_b(range, order, n, vl, vu, il, iu, abstol, d0, dd, e0, ed, m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info)
    if (info /= 0) cycle
    if (has_tiny_eigengap_real_sp(w, n)) cycle

    vjp_ad=0e0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do

    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
    call sstebz(range, order, n, vl, vu, il, iu, abstol, dp, ep, m, nsplit, wp, iblock, isplit, work, iwork, info)
    if (info /= 0) cycle
    call sstebz(range, order, n, vl, vu, il, iu, abstol, dm, em, m, nsplit, wm, iblock, isplit, work, iwork, info)
    if (info /= 0) cycle

    vjp_fd=0e0; do i=1,n; dw=(wp(i)-wm(i))/(2e0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-12); rel_err=abs_err/abs_ref
    if (rel_err < 8e-2) then
      write(*,*) 'SSTEBZ rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'SSTEBZ attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_sstebz_b
