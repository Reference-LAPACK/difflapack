!  CGESDD_BV: parity with CGESDD_B per direction (sbar-only; phase-invariant).
program test_cgesdd_bv
  implicit none

  integer, parameter :: m = 8, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 3
  integer, parameter :: liwork = 8 * max(m, n)
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128

  character, parameter :: jobz = 'S'

  external :: cgesdd, cgesdd_b, cgesdd_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  integer :: iwork(liwork)
  real :: rwork(lrwork)
  complex :: a(lda, n), adb_b(lda, n), adb_bv(ndir, lda, n)
  real :: s(lds), sbar(ndir, lds)
  complex :: u(ldu, k), ubar(ndir, ldu, k), vt(ldvt, n), vtbar(ndir, ldvt, n)
  complex, allocatable :: work(:)
  real :: rval(1), rval2(1), max_b_diff

  iseed = (/961, 1221, 1054, 2349/)
  a = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      call slarnv(1, iseed, 1, rval2)
      a(i, j) = cmplx((rval(1) - 0.5e0) * 0.35e0, (rval2(1) - 0.5e0) * 0.35e0)
    end do
  end do
  do j = 1, min(m, n)
    a(j, j) = a(j, j) + cmplx(0.5e0 * real(j), 0.12e0 * real(j))
  end do

  ubar = (0.0e0, 0.0e0)
  vtbar = (0.0e0, 0.0e0)
  call slarnv(1, iseed, k, sbar)
  sbar = (sbar - 0.5e0) * 0.1e0

  allocate (work(1))
  call cgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
  lwork = int(real(work(1)))
  deallocate (work)
  allocate (work(lwork))

  call cgesdd_bv(jobz, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: CGESDD_BV info = ', info
    stop 1
  end if

  max_b_diff = 0.0e0
  do idir = 1, ndir
    adb_b = (0.0e0, 0.0e0)
    call cgesdd_b(jobz, m, n, a, adb_b, lda, s, sbar(idir, :), u, ubar(idir, :, :), ldu, vt, vtbar(idir, :, :), &
         ldvt, work, lwork, rwork, iwork, info)
    if (info /= 0) then
      print *, 'FAIL: CGESDD_B info = ', info
      stop 1
    end if
    do j = 1, n
      do i = 1, m
        max_b_diff = max(max_b_diff, abs(adb_b(i, j) - adb_bv(idir, i, j)))
      end do
    end do
  end do
  print *, 'Max |CGESDD_BV - CGESDD_B| per entry: ', max_b_diff
  if (max_b_diff > 5.0e-6) stop 1

  print *, 'PASS.'


  write (*, '(1x,a,es12.4)') 'Max rel err (BV vs B): ', max_b_diff

end program test_cgesdd_bv

