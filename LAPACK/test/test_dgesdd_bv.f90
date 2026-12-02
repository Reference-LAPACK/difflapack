! DGESDD_BV: parity with DGESDD_B per direction; VJP vs FD per direction.
program test_dgesdd_bv
  implicit none

  integer, parameter :: m = 8, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  integer, parameter :: liwork = 8 * max(m, n)
  double precision, parameter :: h = 1.0d-5
  double precision, parameter :: fail_tol = 2.0d-3

  character, parameter :: jobz = 'S'

  external :: dgesdd, dgesdd_b, dgesdd_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  integer :: iwork(liwork)
  double precision :: a(lda, n), adb_b(lda, n), adb_bv(ndir, lda, n), ad(lda, n)
  double precision :: s(lds), sbar(ndir, lds), u(ldu, k), ubar(ndir, ldu, k), vt(ldvt, n), vtbar(ndir, ldvt, n)
  double precision :: a_p(lda, n), a_m(lda, n)
  double precision :: s_p(k), s_m(k), u_p(ldu, k), u_m(ldu, k), vt_p(ldvt, n), vt_m(ldvt, n)
  double precision, allocatable :: work(:)
  double precision :: rval(1), j_p, j_m, j_fd, vjp, err, ref, max_b_diff

  iseed = (/521, 1854, 141, 553/)
  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      a(i, j) = (rval(1) - 0.5d0) * 0.35d0
    end do
    a(j, j) = a(j, j) + 0.5d0 * dble(j)
  end do

  do idir = 1, ndir
    call dlarnv(1, iseed, k, sbar(idir, 1))
  end do
  sbar = (sbar - 0.5d0) * 0.1d0
  do idir = 1, ndir
    do j = 1, k
      call dlarnv(1, iseed, ldu, ubar(idir, 1, j))
    end do
  end do
  ubar = (ubar - 0.5d0) * 0.05d0
  do idir = 1, ndir
    do j = 1, n
      call dlarnv(1, iseed, ldvt, vtbar(idir, 1, j))
    end do
  end do
  vtbar = (vtbar - 0.5d0) * 0.05d0

  allocate (work(1))
  call dgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, iwork, info)
  lwork = int(work(1))
  deallocate (work)
  allocate (work(lwork))

  call dgesdd_bv(jobz, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: DGESDD_BV info = ', info
    stop 1
  end if

  max_b_diff = 0.0d0
  do idir = 1, ndir
    call dgesdd_b(jobz, m, n, a, adb_b, lda, s, sbar(idir, :), u, ubar(idir, :, :), ldu, vt, vtbar(idir, :, :), &
         ldvt, work, lwork, iwork, info)
    if (info /= 0) then
      print *, 'FAIL: DGESDD_B info = ', info
      stop 1
    end if
    do j = 1, n
      do i = 1, m
        max_b_diff = max(max_b_diff, abs(adb_b(i, j) - adb_bv(idir, i, j)))
      end do
    end do
  end do
  print *, 'Max |DGESDD_BV - DGESDD_B| per entry: ', max_b_diff
  if (max_b_diff > 1.0d-12) then
    print *, 'FAIL: BV vs B parity'
    stop 1
  end if

  do idir = 1, ndir
    do j = 1, 5
      call dlarnv(1, iseed, lda, ad(1, j))
    end do
    ad = (ad - 0.5d0) * 0.08d0
    vjp = 0.0d0
    do j = 1, n
      do i = 1, m
        vjp = vjp + adb_bv(idir, i, j) * ad(i, j)
      end do
    end do

    a_p = a + h * ad
    call dgesdd(jobz, m, n, a_p, lda, s_p, u_p, ldu, vt_p, ldvt, work, lwork, iwork, info)
    if (info /= 0) stop 1
    j_p = contract_j(m, n, k, ldu, ldvt, u_p, s_p, vt_p, ubar(idir, :, :), sbar(idir, :), vtbar(idir, :, :))

    a_m = a - h * ad
    call dgesdd(jobz, m, n, a_m, lda, s_m, u_m, ldu, vt_m, ldvt, work, lwork, iwork, info)
    if (info /= 0) stop 1
    j_m = contract_j(m, n, k, ldu, ldvt, u_m, s_m, vt_m, ubar(idir, :, :), sbar(idir, :), vtbar(idir, :, :))

    j_fd = (j_p - j_m) / (2.0d0 * h)
    err = abs(j_fd - vjp)
    ref = max(abs(vjp), abs(j_fd), 1.0d-12)
    print *, 'idir, VJP vs FD rel err: ', idir, err / ref
    if (err / ref > fail_tol) then
      print *, 'FAIL: reverse VJP (vector)'
      stop 1
    end if
  end do

  print *, 'PASS.'

contains

  double precision function contract_j(m0, n0, k0, ldu0, ldvt0, uu, ss, vvt, ub, sb, vtb)
    integer, intent(in) :: m0, n0, k0, ldu0, ldvt0
    double precision, intent(in) :: uu(ldu0, k0), ss(k0), vvt(ldvt0, n0)
    double precision, intent(in) :: ub(ldu0, k0), sb(k0), vtb(ldvt0, n0)
    integer :: ii, jj
    contract_j = 0.0d0
    do jj = 1, k0
      do ii = 1, m0
        contract_j = contract_j + ub(ii, jj) * uu(ii, jj)
      end do
    end do
    do jj = 1, k0
      contract_j = contract_j + sb(jj) * ss(jj)
    end do
    do jj = 1, n0
      do ii = 1, k0
        contract_j = contract_j + vtb(ii, jj) * vvt(ii, jj)
      end do
    end do
  end function contract_j

end program test_dgesdd_bv
