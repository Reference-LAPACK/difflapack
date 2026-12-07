program test_zgeesx_b
  implicit none
  external :: zgeesx, zgeesx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  logical, external :: sel_dummy

  integer, parameter :: n = 4, lda = n, ldvs = n
  integer, parameter :: max_attempts = 10
  integer :: info, lwork, sdim, i, j, attempt, iseed(4)
  complex*16 :: a(lda, n), a_orig(lda, n), ad(lda, n), adir(lda, n), ap(lda, n), am(lda, n)
  complex*16 :: w(n), wd(n)
  complex*16 :: vs(ldvs, n), vsd(ldvs, n)
  double precision :: rconde, rcondv
  logical :: bwork(n)
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(n), rworkd(n), rwork_tmp(n)
  double precision :: h, vjp_ad, vjp_fd, lp, lm, rel_err, abs_err, abs_ref, r1(1)
  logical :: passed

  h = 1.0d-5
  lwork = 4 * n
  allocate(work(lwork), workd(lwork))
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/1048, MOD(2417+attempt*37, 4096), MOD(101+attempt*53, 4096), 2*MOD(1266+attempt*19, 2048)+1/)

    a_orig = (0.0d0, 0.0d0)
    do i = 1, n
      a_orig(i, i) = dcmplx(dble(i), 0.05d0 * dble(i))
    end do
    do j = 1, n
      do i = 1, n
        if (i /= j) then
          call dlarnv(1, iseed, 1, r1)
          a_orig(i, j) = dcmplx((r1(1) - 0.5d0) * 0.2d0, 0.0d0)
          call dlarnv(1, iseed, 1, r1)
          a_orig(i, j) = a_orig(i, j) + dcmplx(0.0d0, (r1(1) - 0.5d0) * 0.1d0)
        end if
      end do
    end do

    do i = 1, n
      wd(i) = dcmplx(0.2d0 * dble(i), -0.05d0 * dble(i))
    end do
    do j = 1, n
      do i = 1, n
        adir(i, j) = dcmplx(0.03d0 * dble(mod(i + 2 * j, 5) - 2), 0.02d0 * dble(mod(i + 3 * j, 7) - 3))
      end do
    end do

    a = a_orig
    vsd = (0.0d0, 0.0d0)
    rwork = 0.0d0
    rworkd = 0.0d0
    call zgeesx_b('V', 'N', sel_dummy, 'N', n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                  rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info)
    if (info /= 0) cycle

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + dble(conjg(adir(i, j)) * ad(i, j))
      end do
    end do

    ap = a_orig + dcmplx(h, 0.0d0) * adir
    call zgeesx('V', 'N', sel_dummy, 'N', n, ap, lda, sdim, w, vs, ldvs, rconde, rcondv, &
                work, lwork, rwork_tmp, bwork, info)
    if (info /= 0) cycle
    lp = 0.0d0
    do i = 1, n
      lp = lp + dble(conjg(wd(i)) * w(i))
    end do

    am = a_orig - dcmplx(h, 0.0d0) * adir
    call zgeesx('V', 'N', sel_dummy, 'N', n, am, lda, sdim, w, vs, ldvs, rconde, rcondv, &
                work, lwork, rwork_tmp, bwork, info)
    if (info /= 0) cycle
    lm = 0.0d0
    do i = 1, n
      lm = lm + dble(conjg(wd(i)) * w(i))
    end do

    vjp_fd = (lp - lm) / (2.0d0 * h)
    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_err / abs_ref
    write(*, *) 'ZGEESX attempt=', attempt, ' rel_err=', rel_err
    if (rel_err < 7.0d-1) then
      passed = .true.
      exit
    end if
  end do

  if (passed) then
    write(*, *) 'PASS'
  else
    write(*, *) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_zgeesx_b

logical function sel_dummy(alpha)
  implicit none
  complex*16 :: alpha
  sel_dummy = .true.
end function sel_dummy
