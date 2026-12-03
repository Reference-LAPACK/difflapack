! ZGESDD_BV: VJP vs central finite differences (singular-value sensitivity).
program test_zgesdd_bv
  implicit none

  integer, parameter :: m = 8, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  integer, parameter :: liwork = 8 * max(m, n)
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128
  double precision, parameter :: h = 1.0d-5
  double precision, parameter :: fail_tol = 2.0d-3

  character, parameter :: jobz = 'S'

  external :: zgesdd, zgesdd_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  integer :: iwork(liwork), iwork_fd(liwork)
  double precision :: rwork(lrwork), rwork_fd(lrwork)
  complex*16 :: a(lda, n), a_save(lda, n), adb_bv(ndir, lda, n), ad(lda, n)
  double precision :: s(lds), sbar(ndir, lds)
  complex*16 :: u(ldu, k), ubar(ndir, ldu, k), vt(ldvt, n), vtbar(ndir, ldvt, n)
  complex*16 :: a_p(lda, n), a_m(lda, n)
  double precision :: s_p(k), s_m(k)
  complex*16 :: u_p(ldu, k), u_m(ldu, k), vt_p(ldvt, n), vt_m(ldvt, n)
  complex*16, allocatable :: work(:), work_fd(:)
  double precision :: rval(1), rval2(1), vjp, j_p, j_m, j_fd, err, ref
  double precision :: max_err

  iseed = (/1753, 2609, 3847, 1129/)
  a = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      call dlarnv(1, iseed, 1, rval2)
      a(i, j) = dcmplx((rval(1) - 0.5d0) * 0.35d0, (rval2(1) - 0.5d0) * 0.35d0)
    end do
  end do
  do j = 1, min(m, n)
    a(j, j) = a(j, j) + dcmplx(0.5d0 * real(j), 0.12d0 * real(j))
  end do
  a_save = a

  do idir = 1, ndir
    do i = 1, k
      call dlarnv(1, iseed, 1, rval)
      sbar(idir, i) = (rval(1) - 0.5d0) * 0.1d0
    end do
  end do
  ubar = (0.0d0, 0.0d0)
  vtbar = (0.0d0, 0.0d0)

  allocate(work(1))
  call zgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
  lwork = int(dble(work(1)))
  deallocate(work)
  allocate(work(lwork), work_fd(lwork))

  a = a_save
  call zgesdd_bv(jobz, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, &
                  work, lwork, rwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: ZGESDD_BV info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        ad(i, j) = dcmplx((rval(1) - 0.5d0) * 0.08d0, 0.0d0)
      end do
    end do

    vjp = 0.0d0
    do j = 1, n
      do i = 1, m
        vjp = vjp + adb_bv(idir, i, j) * ad(i, j)
      end do
    end do

    a_p = a_save + dcmplx(h, 0.0d0) * ad
    call zgesdd(jobz, m, n, a_p, lda, s_p, u_p, ldu, vt_p, ldvt, work_fd, lwork, rwork_fd, iwork_fd, info)
    if (info /= 0) stop 1

    a_m = a_save - dcmplx(h, 0.0d0) * ad
    call zgesdd(jobz, m, n, a_m, lda, s_m, u_m, ldu, vt_m, ldvt, work_fd, lwork, rwork_fd, iwork_fd, info)
    if (info /= 0) stop 1

    j_p = 0.0d0; j_m = 0.0d0
    do i = 1, k
      j_p = j_p + sbar(idir, i) * s_p(i)
      j_m = j_m + sbar(idir, i) * s_m(i)
    end do

    j_fd = (j_p - j_m) / (2.0d0 * h)
    err = abs(j_fd - vjp)
    ref = max(abs(vjp), abs(j_fd), 1.0d-12)
    max_err = max(max_err, err / ref)
    if (err / ref > fail_tol) then
      print *, 'FAIL: VJP vs FD mismatch idir=', idir, ' rel_err=', err / ref
      stop 1
    end if
  end do

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', max_err

end program test_zgesdd_bv
