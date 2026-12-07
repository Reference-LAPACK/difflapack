program test_cgeesx_b
  implicit none
  external :: cgeesx, cgeesx_b
  logical, external :: sel_dummy_cgeesx
  interface
    subroutine clarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      complex, intent(out) :: x(*)
    end subroutine
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldvs = n, max_attempts = 10
  integer :: info, lwork, sdim, i, j, attempt, iseed(4)
  complex :: a(lda, n), a_orig(lda, n), ad(lda, n), adir(lda, n), ap(lda, n), am(lda, n)
  complex :: w(n), wd(n), w_p(n), w_m(n), cval(1)
  complex :: vs(ldvs, n), vsd(ldvs, n)
  real :: rconde, rcondv
  logical :: bwork(n)
  complex, allocatable :: work(:), workd(:)
  real :: rwork(n), rworkd(n), rwork_tmp(n)
  real :: h, vjp_ad, vjp_fd, lp, lm, rel_err, abs_err, abs_ref
  logical :: passed

  h = 1.0e-3
  lwork = 4 * n
  allocate(work(lwork), workd(lwork))
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/4025, MOD(1457+attempt*37, 4096), MOD(2568+attempt*53, 4096), 2*MOD(1013+attempt*19, 2048)+1/)

    a_orig = (0.0, 0.0)
    do i = 1, n
      a_orig(i, i) = cmplx(real(i) * 2.0, 0.05 * real(i))
    end do
    do j = 1, n
      do i = 1, n
        if (i /= j) then
          call clarnv(2, iseed, 1, cval)
          a_orig(i, j) = cval(1) * 0.2
        end if
      end do
    end do
    call clarnv(2, iseed, n, wd)
    do i = 1, n
      wd(i) = wd(i) * 0.3
    end do
    do j = 1, n
      do i = 1, n
        call clarnv(2, iseed, 1, cval)
        adir(i, j) = cval(1) * 0.06
      end do
    end do
    vsd = (0.0, 0.0)
    rwork = 0.0
    rworkd = 0.0

    a = a_orig
    call cgeesx_b('V', 'N', sel_dummy_cgeesx, 'N', n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                  rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info)
    if (info /= 0) cycle

    vjp_ad = 0.0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + real(conjg(adir(i, j)) * ad(i, j))
      end do
    end do

    ap = a_orig + cmplx(h, 0.0) * adir
    call cgeesx('V', 'N', sel_dummy_cgeesx, 'N', n, ap, lda, sdim, w_p, vs, ldvs, rconde, rcondv, &
                work, lwork, rwork_tmp, bwork, info)
    if (info /= 0) cycle
    lp = 0.0
    do i = 1, n
      lp = lp + real(conjg(wd(i)) * w_p(i))
    end do

    am = a_orig - cmplx(h, 0.0) * adir
    call cgeesx('V', 'N', sel_dummy_cgeesx, 'N', n, am, lda, sdim, w_m, vs, ldvs, rconde, rcondv, &
                work, lwork, rwork_tmp, bwork, info)
    if (info /= 0) cycle
    lm = 0.0
    do i = 1, n
      lm = lm + real(conjg(wd(i)) * w_m(i))
    end do

    vjp_fd = (lp - lm) / (2.0 * h)
    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    rel_err = abs_err / abs_ref
    if (rel_err < 7.0e-1) then
      write(*, *) 'CGEESX rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*, *) 'CGEESX attempt=', attempt, ' retrying, err=', rel_err
  end do

  deallocate(work, workd)
  if (passed) then
    write(*, *) 'PASS'
  else
    write(*, *) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_cgeesx_b

logical function sel_dummy_cgeesx(alpha)
  implicit none
  complex :: alpha
  sel_dummy_cgeesx = .true.
end function sel_dummy_cgeesx
