! Scalar forward: ZGESDD_D vs central FD on singular values (thin JOBZ='S'); tall and wide.
program test_zgesdd_d
  implicit none

  integer, parameter :: lda = 9, nmax = 8, ldu = 9, ldvt = 8, kmax = 5, liwork = 8 * nmax
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128
  double precision, parameter :: h = 1.0d-7
  double precision, parameter :: fail_tol = 5.0d-4

  character, parameter :: jobz = 'S'

  external :: zgesdd, zgesdd_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, lwork, i, j, ii, icase, m, n, k, iseed(4)
  integer :: iwork(liwork)
  double precision :: rwork(lrwork)
  complex*16 :: a(lda, nmax), ad(lda, nmax), a_fd(lda, nmax)
  double precision :: s(kmax), sd(kmax), s_p(kmax), s_m(kmax)
  complex*16 :: u(ldu, kmax), du(ldu, kmax), vt(ldvt, nmax), dvt(ldvt, nmax)
  complex*16, allocatable :: work(:)
  double precision :: rval(1), rval2(1), abs_err, abs_ref, rel_err, max_rel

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

    iseed = (/2932, MOD(2288+(310 + icase)*7, 4096), MOD(3813+(310 + icase)*13, 4096), 2*MOD(1523+(310 + icase)*19, 2048)+1/)
    a = (0.0d0, 0.0d0)
    ad = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        a(i, j) = dcmplx((rval(1) - 0.5d0) * 0.35d0, (rval2(1) - 0.5d0) * 0.35d0)
      end do
    end do
    do j = 1, min(m, n)
      a(j, j) = a(j, j) + dcmplx(dble(j) * 0.4d0, 0.1d0 * dble(j))
    end do

    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        ad(i, j) = dcmplx((rval(1) - 0.5d0) * 0.15d0, (rval2(1) - 0.5d0) * 0.15d0)
      end do
    end do

    call zgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
    lwork = int(dble(work(1)))
    deallocate (work)
    allocate (work(lwork))

    call zgesdd_d(jobz, m, n, a, ad, lda, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, rwork, iwork, info)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values (ZGESDD_D)', icase
      stop 0
    end if
    if (info /= 0) then
      print *, 'FAIL: ZGESDD_D info = ', info, ' icase = ', icase
      stop 1
    end if

    max_rel = 0.0d0
    do i = 1, k
      a_fd = a
      do j = 1, n
        do ii = 1, m
          a_fd(ii, j) = a(ii, j) + h * ad(ii, j)
        end do
      end do
      call zgesdd(jobz, m, n, a_fd, lda, s_p, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: ZGESDD (+h) info = ', info_fd
        stop 1
      end if
      a_fd = a
      do j = 1, n
        do ii = 1, m
          a_fd(ii, j) = a(ii, j) - h * ad(ii, j)
        end do
      end do
      call zgesdd(jobz, m, n, a_fd, lda, s_m, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: ZGESDD (-h) info = ', info_fd
        stop 1
      end if
      abs_err = abs((s_p(i) - s_m(i)) / (2.0d0 * h) - sd(i))
      abs_ref = max(abs(sd(i)), abs((s_p(i) - s_m(i)) / (2.0d0 * h)), 1.0d-14)
      rel_err = abs_err / abs_ref
      max_rel = max(max_rel, rel_err)
    end do

    print *, 'icase, Max rel error (dS vs FD): ', icase, max_rel
    if (max_rel > fail_tol) then
      print *, 'FAIL: singular value tangent icase = ', icase
      stop 1
    end if

    deallocate (work)
    allocate (work(1))
  end do

  deallocate (work)
  print *, 'PASS.'
end program test_zgesdd_d
