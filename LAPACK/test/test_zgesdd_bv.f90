!  ZGESDD_BV: parity with ZGESDD_B per direction (sbar-only; phase-invariant).
program test_zgesdd_bv
  implicit none

  integer, parameter :: m = 8, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 3
  integer, parameter :: liwork = 8 * max(m, n)
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128

  character, parameter :: jobz = 'S'

  external :: zgesdd, zgesdd_b, zgesdd_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  integer :: iwork(liwork)
  double precision :: rwork(lrwork)
  complex*16 :: a(lda, n), adb_b(lda, n), adb_bv(ndir, lda, n)
  double precision :: s(lds), sbar(ndir, lds)
  complex*16 :: u(ldu, k), ubar(ndir, ldu, k), vt(ldvt, n), vtbar(ndir, ldvt, n)
  complex*16, allocatable :: work(:)
  double precision :: rval(1), rval2(1), max_b_diff

  iseed = (/2945, 3260, 3779, 1273/)
  a = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      call dlarnv(1, iseed, 1, rval2)
      a(i, j) = dcmplx((rval(1) - 0.5d0) * 0.35d0, (rval2(1) - 0.5d0) * 0.35d0)
    end do
  end do
  do j = 1, min(m, n)
    a(j, j) = a(j, j) + dcmplx(0.5d0 * dble(j), 0.12d0 * dble(j))
  end do

  ubar = (0.0d0, 0.0d0)
  vtbar = (0.0d0, 0.0d0)
  call dlarnv(1, iseed, k, sbar)
  sbar = (sbar - 0.5d0) * 0.1d0

  allocate (work(1))
  call zgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
  lwork = int(dble(work(1)))
  deallocate (work)
  allocate (work(lwork))

  call zgesdd_bv(jobz, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: ZGESDD_BV info = ', info
    stop 1
  end if

  max_b_diff = 0.0d0
  do idir = 1, ndir
    adb_b = (0.0d0, 0.0d0)
    call zgesdd_b(jobz, m, n, a, adb_b, lda, s, sbar(idir, :), u, ubar(idir, :, :), ldu, vt, vtbar(idir, :, :), &
         ldvt, work, lwork, rwork, iwork, info)
    if (info /= 0) then
      print *, 'FAIL: ZGESDD_B info = ', info
      stop 1
    end if
    do j = 1, n
      do i = 1, m
        max_b_diff = max(max_b_diff, cdabs(adb_b(i, j) - adb_bv(idir, i, j)))
      end do
    end do
  end do
  print *, 'Max |ZGESDD_BV - ZGESDD_B| per entry: ', max_b_diff
  if (max_b_diff > 1.0d-10) stop 1

  print *, 'PASS.'


  write (*, '(1x,a,es12.4)') 'Max rel err (BV vs B): ', max_b_diff

end program test_zgesdd_bv

