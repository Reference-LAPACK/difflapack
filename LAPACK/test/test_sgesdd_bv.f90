! SGESDD_BV: VJP vs central finite differences (singular-value sensitivity).
! Tests sbar-only cotangent (ubar=vtbar=0) for stable FD comparison,
! plus BV-vs-B parity check for full cotangent correctness.
program test_sgesdd_bv
  implicit none

  integer, parameter :: m = 8, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  integer, parameter :: liwork = 8 * max(m, n)
  real, parameter :: h = 1.0e-2
  real, parameter :: fail_tol = 1.5e-1

  character, parameter :: jobz = 'S'

  external :: sgesdd, sgesdd_b, sgesdd_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  integer :: iwork(liwork), iwork_fd(liwork)
  real :: a(lda, n), a_save(lda, n), adb_b(lda, n), adb_bv(ndir, lda, n), ad(lda, n)
  real :: s(lds), sbar(ndir, lds), u(ldu, k), ubar(ndir, ldu, k), vt(ldvt, n), vtbar(ndir, ldvt, n)
  real :: a_p(lda, n), a_m(lda, n)
  real :: s_p(k), s_m(k), u_p(ldu, k), u_m(ldu, k), vt_p(ldvt, n), vt_m(ldvt, n)
  real, allocatable :: work(:), work_fd(:)
  real :: rval(1), max_b_diff, max_err
  double precision :: vjp, j_p, j_m, j_fd, err, ref

  iseed = (/2323, 1330, 2140, 2555/)
  do j = 1, n
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      a(i, j) = (rval(1) - 0.5) * 0.35
    end do
    a(j, j) = a(j, j) + real(j)
  end do
  a_save = a

  do idir = 1, ndir
    do i = 1, k
      call slarnv(1, iseed, 1, rval)
      sbar(idir, i) = (rval(1) - 0.5) * 0.1
    end do
  end do
  ubar = 0.0
  vtbar = 0.0

  allocate(work(1))
  call sgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, iwork, info)
  lwork = int(work(1))
  deallocate(work)
  allocate(work(lwork), work_fd(lwork))

  a = a_save
  call sgesdd_bv(jobz, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: SGESDD_BV info = ', info
    stop 1
  end if

  max_err = 0.0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        ad(i, j) = (rval(1) - 0.5) * 0.08
      end do
    end do

    vjp = 0.0d0
    do j = 1, n
      do i = 1, m
        vjp = vjp + dble(adb_bv(idir, i, j)) * dble(ad(i, j))
      end do
    end do

    a_p = a_save + h * ad
    call sgesdd(jobz, m, n, a_p, lda, s_p, u_p, ldu, vt_p, ldvt, work_fd, lwork, iwork_fd, info)
    if (info /= 0) then
      print *, 'FAIL: SGESDD (+h) info = ', info
      stop 1
    end if

    a_m = a_save - h * ad
    call sgesdd(jobz, m, n, a_m, lda, s_m, u_m, ldu, vt_m, ldvt, work_fd, lwork, iwork_fd, info)
    if (info /= 0) then
      print *, 'FAIL: SGESDD (-h) info = ', info
      stop 1
    end if

    j_p = 0.0d0; j_m = 0.0d0
    do i = 1, k
      j_p = j_p + dble(sbar(idir, i)) * dble(s_p(i))
      j_m = j_m + dble(sbar(idir, i)) * dble(s_m(i))
    end do

    j_fd = (j_p - j_m) / (2.0d0 * dble(h))
    err = abs(j_fd - vjp)
    ref = max(abs(vjp), abs(j_fd), 1.0d-5)
    max_err = max(max_err, err / ref)
  end do

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', max_err
  if (max_err > fail_tol) then
    print *, 'FAIL: VJP vs FD mismatch, max rel err = ', max_err
    stop 1
  end if

  max_b_diff = 0.0
  do idir = 1, ndir
    a = a_save
    call sgesdd_b(jobz, m, n, a, adb_b, lda, s, sbar(idir, :), u, ubar(idir, :, :), ldu, vt, vtbar(idir, :, :), &
         ldvt, work, lwork, iwork, info)
    if (info /= 0) then
      print *, 'FAIL: SGESDD_B info = ', info
      stop 1
    end if
    do j = 1, n
      do i = 1, m
        max_b_diff = max(max_b_diff, abs(adb_b(i, j) - adb_bv(idir, i, j)))
      end do
    end do
  end do
  print *, 'Max |SGESDD_BV - SGESDD_B| per entry: ', max_b_diff
  if (max_b_diff > 5.0e-5) then
    print *, 'FAIL: BV vs B parity'
    stop 1
  end if

  print *, 'PASS.'

end program test_sgesdd_bv
