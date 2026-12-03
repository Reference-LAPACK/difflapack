! Vector forward: ZGESDD_DV vs central FD on singular values per direction.
program test_zgesdd_dv
  implicit none

  integer, parameter :: m = 9, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  integer, parameter :: liwork = 8 * max(m, n)
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128
  double precision, parameter :: h = 1.0d-7
  double precision, parameter :: fail_tol = 5.0d-4

  character, parameter :: jobz = 'S'

  external :: zgesdd, zgesdd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, lwork, i, j, idir, ii, iseed(4)
  integer :: iwork(liwork)
  double precision :: rwork(lrwork)
  complex*16 :: a(lda, n), ad(ndir, lda, n), a_fd(lda, n)
  double precision :: s(lds), sd(ndir, lds), s_p(k), s_m(k)
  complex*16 :: u(ldu, k), du(ndir, ldu, k), vt(ldvt, n), dvt(ndir, ldvt, n)
  complex*16, allocatable :: work(:)
  double precision :: rval(1), rval2(1), abs_err, abs_ref, rel_err, max_rel

  iseed = (/591, 1185, 3351, 3049/)
  a = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      call dlarnv(1, iseed, 1, rval2)
      a(i, j) = dcmplx((rval(1) - 0.5d0) * 0.4d0, (rval2(1) - 0.5d0) * 0.4d0)
    end do
    a(j, j) = a(j, j) + dcmplx(dble(j), 0.05d0 * dble(j))
  end do

  do idir = 1, ndir
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        ad(idir, i, j) = dcmplx((rval(1) - 0.5d0) * 0.2d0, (rval2(1) - 0.5d0) * 0.2d0)
      end do
    end do
  end do

  allocate (work(1))
  call zgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
  lwork = int(dble(work(1)))
  deallocate (work)
  allocate (work(lwork))

  call zgesdd_dv(jobz, m, n, lda, n, lds, a, ad, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, rwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values (ZGESDD_DV)'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: ZGESDD_DV info = ', info
    stop 1
  end if

  max_rel = 0.0d0
  do idir = 1, ndir
    do i = 1, k
      a_fd = a
      do j = 1, n
        do ii = 1, m
          a_fd(ii, j) = a(ii, j) + h * ad(idir, ii, j)
        end do
      end do
      call zgesdd(jobz, m, n, a_fd, lda, s_p, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info_fd)
      if (info_fd /= 0) stop 1
      a_fd = a
      do j = 1, n
        do ii = 1, m
          a_fd(ii, j) = a(ii, j) - h * ad(idir, ii, j)
        end do
      end do
      call zgesdd(jobz, m, n, a_fd, lda, s_m, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info_fd)
      if (info_fd /= 0) stop 1
      abs_err = abs((s_p(i) - s_m(i)) / (2.0d0 * h) - sd(idir, i))
      abs_ref = max(abs(sd(idir, i)), abs((s_p(i) - s_m(i)) / (2.0d0 * h)), 1.0d-14)
      max_rel = max(max_rel, abs_err / abs_ref)
    end do
  end do

  print *, 'Max rel error (dS vs FD, all dirs): ', max_rel
  if (max_rel > fail_tol) stop 1
  print *, 'PASS.'
end program test_zgesdd_dv
