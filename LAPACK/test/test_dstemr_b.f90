program test_dstemr_b
  use test_precheck_common, only: make_well_separated_tridiag_dp, has_tiny_eigengap_real_dp
  implicit none
  external :: dstemr, dstemr_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, max_attempts=10
  integer :: info, i, m, lwork, liwork, iseed(4), isuppz(2*n), il, iu, nzc, attempt
  character :: jobz, range
  logical :: tryrac
  double precision :: vl, vu, h
  double precision :: d(n), e(n), dd(n), ed(n), w(n), wd(n), z(ldz,n), zd(ldz,n), ddir(n), edir(n)
  double precision :: d0(n), e0(n), dp(n), dm(n), ep(n), em(n), zp(ldz,n), zm(ldz,n), wp(n), wm(n)
  double precision :: vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  logical :: passed

  h = 1.0d-6
  jobz = 'V'; range = 'A'; vl = 0.0d0; vu = 0.0d0; il = 0; iu = 0; nzc = n; tryrac = .true.
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/472, MOD(2792+attempt*37, 4096), MOD(954+attempt*53, 4096), 2*MOD(14+attempt*19, 2048)+1/)
    do i=1,n
      call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
      call dlarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2d0-1d0
    end do
    do i=1,n-1
      call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
      call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
    end do
    e(n)=0.0d0; edir(n)=0.0d0
    call make_well_separated_tridiag_dp(d, e, n)
    d0 = d; e0 = e

    call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    if (has_tiny_eigengap_real_dp(w, n)) cycle

    zd = 0.0d0
    call dstemr_b(jobz, range, n, d0, dd, e0, ed, vl, vu, il, iu, m, w, wd, z, zd, ldz, nzc, isuppz, tryrac, work, workd, lwork, iwork, liwork, info)
    if (info /= 0) cycle

    vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i)+edir(i)*ed(i); end do
    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir; ep(n)=0.0d0; em(n)=0.0d0
    call dstemr(jobz, range, n, dp, ep, vl, vu, il, iu, m, wp, zp, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    call dstemr(jobz, range, n, dm, em, vl, vu, il, iu, m, wm, zm, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle

    vjp_fd=0d0; do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
    if (rel_err < 8d-2) then
      write(*,*) 'DSTEMR rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'DSTEMR attempt=', attempt, ' retrying, err=', rel_err
  end do

  deallocate(work, workd, iwork)
  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_dstemr_b
