! CGESDD_BV: VJP vs central finite differences (singular-value sensitivity).
program test_cgesdd_bv
  implicit none

  integer, parameter :: m = 8, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  integer, parameter :: liwork = 8 * max(m, n)
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 5.0e-2

  character, parameter :: jobz = 'S'

  external :: cgesdd, cgesdd_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  integer :: iwork(liwork), iwork_fd(liwork)
  real :: rwork(lrwork), rwork_fd(lrwork)
  complex :: a(lda, n), a_save(lda, n), adb_bv(ndir, lda, n), ad(lda, n)
  real :: s(lds), sbar(ndir, lds)
  complex :: u(ldu, k), ubar(ndir, ldu, k), vt(ldvt, n), vtbar(ndir, ldvt, n)
  complex :: a_p(lda, n), a_m(lda, n)
  real :: s_p(k), s_m(k)
  complex :: u_p(ldu, k), u_m(ldu, k), vt_p(ldvt, n), vt_m(ldvt, n)
  complex, allocatable :: work(:), work_fd(:)
  real :: rval(1), rval2(1), vjp, j_p, j_m, j_fd, err, ref
  real :: max_err

  iseed = (/2817, 1443, 3109, 2171/)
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
  a_save = a

  do idir = 1, ndir
    do i = 1, k
      call slarnv(1, iseed, 1, rval)
      sbar(idir, i) = (rval(1) - 0.5e0) * 0.1e0
    end do
  end do
  ubar = (0.0e0, 0.0e0)
  vtbar = (0.0e0, 0.0e0)

  allocate(work(1))
  call cgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
  lwork = int(real(work(1)))
  deallocate(work)
  allocate(work(lwork), work_fd(lwork))

  a = a_save
  call cgesdd_bv(jobz, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, &
                  work, lwork, rwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: CGESDD_BV info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        ad(i, j) = cmplx((rval(1) - 0.5e0) * 0.08e0, 0.0e0)
      end do
    end do

    vjp = 0.0e0
    do j = 1, n
      do i = 1, m
        vjp = vjp + adb_bv(idir, i, j) * ad(i, j)
      end do
    end do

    a_p = a_save + cmplx(h, 0.0e0) * ad
    call cgesdd(jobz, m, n, a_p, lda, s_p, u_p, ldu, vt_p, ldvt, work_fd, lwork, rwork_fd, iwork_fd, info)
    if (info /= 0) stop 1

    a_m = a_save - cmplx(h, 0.0e0) * ad
    call cgesdd(jobz, m, n, a_m, lda, s_m, u_m, ldu, vt_m, ldvt, work_fd, lwork, rwork_fd, iwork_fd, info)
    if (info /= 0) stop 1

    j_p = 0.0e0; j_m = 0.0e0
    do i = 1, k
      j_p = j_p + sbar(idir, i) * s_p(i)
      j_m = j_m + sbar(idir, i) * s_m(i)
    end do

    j_fd = (j_p - j_m) / (2.0e0 * h)
    err = abs(j_fd - vjp)
    ref = max(abs(vjp), abs(j_fd), 1.0e-8)
    max_err = max(max_err, err / ref)
    if (err / ref > fail_tol) then
      print *, 'FAIL: VJP vs FD mismatch idir=', idir, ' rel_err=', err / ref
      stop 1
    end if
  end do

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', max_err

end program test_cgesdd_bv
