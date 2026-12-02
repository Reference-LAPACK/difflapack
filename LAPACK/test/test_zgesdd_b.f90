!  ZGESDD_B: sbar-only pullback equals U diag(SBAR) VT when UBAR=VTBAR=0 (JOBZ='S').
program test_zgesdd_b
  implicit none

  integer, parameter :: lda = 9, nmax = 8, ldu = 9, ldvt = 8, kmax = 5, liwork = 8 * nmax
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128

  character, parameter :: jobz = 'S'

  external :: zgesdd, zgesdd_b, zgemm
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, icase, m, n, k, iseed(4)
  integer :: iwork(liwork)
  double precision :: rwork(lrwork)
  complex*16 :: a(lda, nmax), adb(lda, nmax), aref(lda, nmax)
  double precision :: s(kmax), sbar(kmax)
  complex*16 :: u(ldu, kmax), ubar(ldu, kmax), vt(ldvt, nmax), vtbar(ldvt, nmax)
  complex*16 :: tmpmk(ldu, kmax), cref(kmax, kmax)
  complex*16, allocatable :: work(:)
  double precision :: rval(1), rval2(1), s_only_err

  allocate (work(1))

  do icase = 1, 2
    if (icase == 1) then
      m = 9
      n = 5
    else
      m = 5
      n = 8
    end if
    k = min(m, n)

    iseed = (/882, MOD(2054+(511 + icase)*7, 4096), MOD(1548+(511 + icase)*13, 4096), 2*MOD(1334+(511 + icase)*19, 2048)+1/)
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

    call dlarnv(1, iseed, k, sbar)
    sbar(1:k) = (sbar(1:k) - 0.5d0) * 0.1d0
    ubar = (0.0d0, 0.0d0)
    vtbar = (0.0d0, 0.0d0)

    call zgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
    lwork = int(dble(work(1)))
    deallocate (work)
    allocate (work(lwork))

    call zgesdd_b(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values (ZGESDD_B sbar-only)', icase
      stop 0
    end if
    if (info /= 0) then
      print *, 'FAIL: ZGESDD_B info = ', info, ' icase = ', icase
      stop 1
    end if

    cref = (0.0d0, 0.0d0)
    do i = 1, k
      cref(i, i) = dcmplx(sbar(i), 0.0d0)
    end do
    call zgemm('N', 'N', m, k, k, (1.0d0, 0.0d0), u, ldu, cref, kmax, (0.0d0, 0.0d0), tmpmk, ldu)
    call zgemm('N', 'N', m, n, k, (1.0d0, 0.0d0), tmpmk, ldu, vt, ldvt, (0.0d0, 0.0d0), aref, lda)

    s_only_err = 0.0d0
    do j = 1, n
      do i = 1, m
        s_only_err = max(s_only_err, cdabs(adb(i, j) - aref(i, j)))
      end do
    end do
    print *, 'icase, Max err |ADB - U diag(SBAR) VT| (ubar=vtbar=0): ', icase, s_only_err
    if (s_only_err > 1.0d-9) then
      print *, 'FAIL: sbar-only icase = ', icase
      stop 1
    end if

    deallocate (work)
    allocate (work(1))
  end do

  deallocate (work)
  print *, 'PASS.'

end program test_zgesdd_b
