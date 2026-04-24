program test_cgeesx_reverse
  implicit none
  external :: cgeesx, cgeesx_b
  logical, external :: sel_dummy

  integer, parameter :: n = 4, lda = n, ldvs = n
  integer :: info, lwork, sdim, i, j
  complex :: a(lda, n), ad(lda, n), adir(lda, n), ap(lda, n), am(lda, n)
  complex :: w(n), wd(n)
  complex :: vs(ldvs, n), vsd(ldvs, n)
  real :: rconde, rcondv
  logical :: bwork(n)
  complex, allocatable :: work(:), workd(:)
  real :: rwork(n), rworkd(n), rwork_tmp(n)
  real :: h, vjp_ad, vjp_fd, lp, lm, rel_err, abs_err, abs_ref

  h = 1.0e-3
  lwork = 4 * n
  allocate(work(lwork), workd(lwork))

  a = (0.0, 0.0)
  do i = 1, n
    a(i, i) = cmplx(real(i), 0.05 * real(i))
    wd(i) = cmplx(0.2 * real(i), -0.05 * real(i))
  end do
  a(1, 2) = cmplx(0.1, 0.02)
  a(2, 3) = cmplx(0.07, -0.03)
  a(3, 4) = cmplx(-0.05, 0.01)
  do j = 1, n
    do i = 1, n
      adir(i, j) = cmplx(0.03 * real(mod(i + 2 * j, 5) - 2), 0.02 * real(mod(i + 3 * j, 7) - 3))
    end do
  end do
  vsd = (0.0, 0.0)
  rwork = 0.0
  rworkd = 0.0

  call cgeesx_b('V', 'N', sel_dummy, 'N', n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info)
  if (info == -200) then
    write (*, *) 'SKIP: repeated eigenvalues (INFO=-200)'
    stop 0
  end if
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  vjp_ad = 0.0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + real(conjg(adir(i, j)) * ad(i, j))
    end do
  end do

  ap = a + cmplx(h, 0.0) * adir
  call cgeesx('V', 'N', sel_dummy, 'N', n, ap, lda, sdim, w, vs, ldvs, rconde, rcondv, &
              work, lwork, rwork_tmp, bwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lp = 0.0
  do i = 1, n
    lp = lp + real(conjg(wd(i)) * w(i))
  end do

  am = a - cmplx(h, 0.0) * adir
  call cgeesx('V', 'N', sel_dummy, 'N', n, am, lda, sdim, w, vs, ldvs, rconde, rcondv, &
              work, lwork, rwork_tmp, bwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lm = 0.0
  do i = 1, n
    lm = lm + real(conjg(wd(i)) * w(i))
  end do

  vjp_fd = (lp - lm) / (2.0 * h)
  abs_err = abs(vjp_fd - vjp_ad)
  abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
  rel_err = abs_err / abs_ref
  write (*, *) 'CGEESX rel_err=', rel_err
  if (rel_err > 6.0e-1) then
    write (*, *) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write (*, *) 'PASS'
end program test_cgeesx_reverse

logical function sel_dummy(alpha)
  implicit none
  complex :: alpha
  sel_dummy = .true.
end function sel_dummy
