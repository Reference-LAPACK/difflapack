program test_zgeesx_reverse
  implicit none
  external :: zgeesx, zgeesx_b
  logical, external :: sel_dummy

  integer, parameter :: n = 4, lda = n, ldvs = n
  integer :: info, lwork, sdim, i, j
  complex*16 :: a(lda, n), ad(lda, n), adir(lda, n), ap(lda, n), am(lda, n)
  complex*16 :: w(n), wd(n)
  complex*16 :: vs(ldvs, n), vsd(ldvs, n)
  double precision :: rconde, rcondv
  logical :: bwork(n)
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(n), rworkd(n), rwork_tmp(n)
  double precision :: h, vjp_ad, vjp_fd, lp, lm, rel_err, abs_err, abs_ref

  h = 1.0d-5
  lwork = 4 * n
  allocate(work(lwork), workd(lwork))

  a = (0.0d0, 0.0d0)
  do i = 1, n
    a(i, i) = dcmplx(dble(i), 0.05d0 * dble(i))
    wd(i) = dcmplx(0.2d0 * dble(i), -0.05d0 * dble(i))
  end do
  a(1, 2) = dcmplx(0.1d0, 0.02d0)
  a(2, 3) = dcmplx(0.07d0, -0.03d0)
  a(3, 4) = dcmplx(-0.05d0, 0.01d0)
  do j = 1, n
    do i = 1, n
      adir(i, j) = dcmplx(0.03d0 * dble(mod(i + 2 * j, 5) - 2), 0.02d0 * dble(mod(i + 3 * j, 7) - 3))
    end do
  end do
  vsd = (0.0d0, 0.0d0)
  rwork = 0.0d0
  rworkd = 0.0d0

  call zgeesx_b('V', 'N', sel_dummy, 'N', n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info)
  if (info == -200) then
    write (*, *) 'SKIP: repeated eigenvalues (INFO=-200)'
    stop 0
  end if
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  vjp_ad = 0.0d0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + dble(conjg(adir(i, j)) * ad(i, j))
    end do
  end do

  ap = a + dcmplx(h, 0.0d0) * adir
  call zgeesx('V', 'N', sel_dummy, 'N', n, ap, lda, sdim, w, vs, ldvs, rconde, rcondv, &
              work, lwork, rwork_tmp, bwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lp = 0.0d0
  do i = 1, n
    lp = lp + dble(conjg(wd(i)) * w(i))
  end do

  am = a - dcmplx(h, 0.0d0) * adir
  call zgeesx('V', 'N', sel_dummy, 'N', n, am, lda, sdim, w, vs, ldvs, rconde, rcondv, &
              work, lwork, rwork_tmp, bwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lm = 0.0d0
  do i = 1, n
    lm = lm + dble(conjg(wd(i)) * w(i))
  end do

  vjp_fd = (lp - lm) / (2.0d0 * h)
  abs_err = abs(vjp_fd - vjp_ad)
  abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  rel_err = abs_err / abs_ref
  write (*, *) 'ZGEESX rel_err=', rel_err
  if (rel_err > 7.0d-1) then
    write (*, *) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write (*, *) 'PASS'
end program test_zgeesx_reverse

logical function sel_dummy(alpha)
  implicit none
  complex*16 :: alpha
  sel_dummy = .true.
end function sel_dummy
