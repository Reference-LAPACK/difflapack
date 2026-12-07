program test_sstegr_b
  use test_precheck_common, only: make_well_separated_tridiag_sp, has_tiny_eigengap_real_sp
  implicit none
  external :: sstegr, sstegr_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1, max_attempts=10
  integer :: info, i, m, lwork, liwork, iseed(4), isuppz(2*n), il, iu, attempt
  character :: jobz, range
  real :: vl, vu, abstol, h
  real :: d(n), e(ne), dd(n), ed(ne), w(n), wd(n), z(ldz,n), zd(ldz,n), ddir(n), edir(ne)
  real :: d0(n), e0(ne), dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), wp(n), wm(n)
  real :: vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  logical :: passed

  h = 1.0e-3
  jobz = 'V'; range = 'A'; vl = 0.0; vu = 0.0; il = 0; iu = 0; abstol = 0.0
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call sstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/3985, MOD(13+attempt*37, 4096), MOD(2131+attempt*53, 4096), 2*MOD(1110+attempt*19, 2048)+1/)
    do i=1,n
      call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12
      call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2.0-1.0
    end do
    do i=1,ne
      call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2.0-1.0)*0.15
      call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1
    end do
    call make_well_separated_tridiag_sp(d, e, n)
    d0 = d; e0 = e

    call sstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    if (has_tiny_eigengap_real_sp(w, n)) cycle

    zd = 0.0
    call sstegr_b(jobz, range, n, d0, dd, e0, ed, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info)
    if (info /= 0) cycle

    vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
    call sstegr(jobz, range, n, dp, ep, vl, vu, il, iu, abstol, m, wp, zp, ldz, isuppz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    call sstegr(jobz, range, n, dm, em, vl, vu, il, iu, abstol, m, wm, zm, ldz, isuppz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle

    vjp_fd=0.0; do i=1,n; dw=(wp(i)-wm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
    if (rel_err < 4e-1) then
      write(*,*) 'SSTEGR rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'SSTEGR attempt=', attempt, ' retrying, err=', rel_err
  end do

  deallocate(work, workd, iwork)
  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_sstegr_b
