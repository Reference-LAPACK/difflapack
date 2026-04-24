!  CGESDD_B: sbar-only pullback equals U diag(SBAR) VT when UBAR=VTBAR=0 (JOBZ='S').
program test_cgesdd_reverse
  implicit none

  integer, parameter :: lda = 9, nmax = 8, ldu = 9, ldvt = 8, kmax = 5, liwork = 8 * nmax
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128

  character, parameter :: jobz = 'S'

  external :: cgesdd, cgesdd_b, cgemm

  integer :: info, lwork, i, j, icase, m, n, k, seed_array(33)
  integer :: iwork(liwork)
  real :: rwork(lrwork)
  complex :: a(lda, nmax), adb(lda, nmax), aref(lda, nmax)
  real :: s(kmax), sbar(kmax)
  complex :: u(ldu, kmax), ubar(ldu, kmax), vt(ldvt, nmax), vtbar(ldvt, nmax)
  complex :: tmpmk(ldu, kmax), cref(kmax, kmax)
  complex, allocatable :: work(:)
  real :: rval, rval2, s_only_err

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

    seed_array = 611 + icase
    call random_seed(put=seed_array)
    a = (0.0e0, 0.0e0)
    do j = 1, n
      do i = 1, m
        call random_number(rval)
        call random_number(rval2)
        a(i, j) = cmplx((rval - 0.5e0) * 0.35e0, (rval2 - 0.5e0) * 0.35e0)
      end do
    end do
    do j = 1, min(m, n)
      a(j, j) = a(j, j) + cmplx(0.5e0 * real(j), 0.12e0 * real(j))
    end do

    call random_number(sbar(1:k))
    sbar(1:k) = (sbar(1:k) - 0.5e0) * 0.1e0
    ubar = (0.0e0, 0.0e0)
    vtbar = (0.0e0, 0.0e0)

    call cgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
    lwork = int(real(work(1)))
    deallocate (work)
    allocate (work(lwork))

    call cgesdd_b(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values (CGESDD_B sbar-only)', icase
      stop 0
    end if
    if (info /= 0) then
      print *, 'FAIL: CGESDD_B info = ', info, ' icase = ', icase
      stop 1
    end if

    cref = (0.0e0, 0.0e0)
    do i = 1, k
      cref(i, i) = cmplx(sbar(i), 0.0e0)
    end do
    call cgemm('N', 'N', m, k, k, (1.0e0, 0.0e0), u, ldu, cref, kmax, (0.0e0, 0.0e0), tmpmk, ldu)
    call cgemm('N', 'N', m, n, k, (1.0e0, 0.0e0), tmpmk, ldu, vt, ldvt, (0.0e0, 0.0e0), aref, lda)

    s_only_err = 0.0e0
    do j = 1, n
      do i = 1, m
        s_only_err = max(s_only_err, abs(adb(i, j) - aref(i, j)))
      end do
    end do
    print *, 'icase, Max |ADB - U diag(SBAR) VT| (ubar=vtbar=0): ', icase, s_only_err
    if (s_only_err > 1.0e-6) then
      print *, 'FAIL: sbar-only icase = ', icase
      stop 1
    end if

    deallocate (work)
    allocate (work(1))
  end do

  deallocate (work)
  print *, 'PASS.'

end program test_cgesdd_reverse
