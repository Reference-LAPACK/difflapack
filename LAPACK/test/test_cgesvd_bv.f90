!  CGESVD_BV: multi-direction sbar-only identity vs U diag(SBAR) VT (UBAR=VTBAR=0).
program test_cgesvd_bv
  implicit none

  integer, parameter :: lda = 7, nmax = 6, ldu = 7, ldvt = 6, kmax = 4, lds = kmax, lrwork = 5 * nmax, ndir = 3

  character, parameter :: jobu = 'S', jobvt = 'S'

  external :: cgesvd, cgesvd_bv, cgemm
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, m, n, k, iseed(4)
  real :: rwork(lrwork)
  complex :: a(lda, nmax), aref(lda, nmax)
  complex, allocatable :: adb_bv(:, :, :)
  real :: s(lds), sbar(ndir, lds)
  complex :: u(ldu, lds), ubar(ndir, ldu, lds), vt(ldvt, nmax), vtbar(ndir, ldvt, nmax)
  complex :: tmpmk(ldu, lds), cref(lds, lds)
  complex, allocatable :: work(:)
  real :: rval(1), rval2(1), max_err

  m = 7
  n = 4
  k = min(m, n)
  allocate (adb_bv(ndir, lda, n))

  iseed = (/3976, 2337, 1157, 3765/)
  ! Well-separated spectrum (helps CGESVD_B internal eps_sep paths in other tests).
  a = (0.0e0, 0.0e0)
  do j = 1, n
    a(j, j) = cmplx(4.0e0**(2.0e0 * real(j)), 0.05e0 * real(j))
  end do
  do j = 1, n
    do i = 1, min(m, j - 1)
      call slarnv(1, iseed, 1, rval)
      call slarnv(1, iseed, 1, rval2)
      a(i, j) = cmplx((rval(1) - 0.5e0) * 0.04e0, (rval2(1) - 0.5e0) * 0.04e0)
    end do
  end do

  do idir = 1, ndir
    call slarnv(1, iseed, k, sbar(idir, 1))
    sbar(idir, 1:k) = (sbar(idir, 1:k) - 0.5e0) * 0.08e0
  end do

  allocate (work(1))
  call cgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, info)
  lwork = int(real(work(1)))
  deallocate (work)
  allocate (work(lwork))

  ubar = (0.0e0, 0.0e0)
  vtbar = (0.0e0, 0.0e0)

  adb_bv = (0.0e0, 0.0e0)
  call cgesvd_bv(jobu, jobvt, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, info, ndir)
  if (info /= 0) then
    print *, 'FAIL: CGESVD_BV info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do idir = 1, ndir
    cref = (0.0e0, 0.0e0)
    do i = 1, k
      cref(i, i) = cmplx(sbar(idir, i), 0.0e0)
    end do
    call cgemm('N', 'N', m, k, k, (1.0e0, 0.0e0), u, ldu, cref, lds, (0.0e0, 0.0e0), tmpmk, ldu)
    call cgemm('N', 'N', m, n, k, (1.0e0, 0.0e0), tmpmk, ldu, vt, ldvt, (0.0e0, 0.0e0), aref, lda)
    do j = 1, n
      do i = 1, m
        max_err = max(max_err, abs(aref(i, j) - adb_bv(idir, i, j)))
      end do
    end do
  end do
  print *, 'Max err |ADB - U diag(SBAR) VT| per entry: ', max_err
  if (max_err > 5.0e-6) stop 1

  deallocate (work)
  deallocate (adb_bv)
  print *, 'PASS.'

end program test_cgesvd_bv
