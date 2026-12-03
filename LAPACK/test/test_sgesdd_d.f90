! Scalar forward: SGESDD_D vs central FD on singular values (thin JOBZ='S'); tall and wide.
program test_sgesdd_d
  implicit none

  integer, parameter :: lda = 9, nmax = 8, ldu = 9, ldvt = 8, kmax = 5, liwork = 8 * nmax
  real, parameter :: h = 5.0e-3
  real, parameter :: fail_tol = 6.0e-2

  character, parameter :: jobz = 'S'

  external :: sgesdd, sgesdd_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, lwork, i, j, ii, icase, m, n, k, iseed(4)
  integer :: iwork(liwork)
  real :: a(lda, nmax), ad(lda, nmax), a_fd(lda, nmax)
  real :: s(kmax), sd(kmax), s_p(kmax), s_m(kmax)
  real :: u(ldu, kmax), du(ldu, kmax), vt(ldvt, nmax), dvt(ldvt, nmax)
  real, allocatable :: work(:)
  real :: rval(1), abs_err, abs_ref, rel_err, max_rel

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

    iseed = (/1991, MOD(2170+(200 + icase)*7, 4096), MOD(1082+(200 + icase)*13, 4096), 2*MOD(1965+(200 + icase)*19, 2048)+1/)
    a = 0.0
    ad = 0.0
    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        a(i, j) = (rval(1) - 0.5) * 0.4
      end do
    end do
    do j = 1, min(m, n)
      a(j, j) = a(j, j) + real(j)
    end do

    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        ad(i, j) = (rval(1) - 0.5) * 0.2
      end do
    end do

    call sgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, iwork, info)
    lwork = int(work(1))
    deallocate (work)
    allocate (work(lwork))

    call sgesdd_d(jobz, m, n, a, ad, lda, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, iwork, info)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values (SGESDD_D)', icase
      stop 0
    end if
    if (info /= 0) then
      print *, 'FAIL: SGESDD_D info = ', info, ' icase = ', icase
      stop 1
    end if

    max_rel = 0.0
    do i = 1, k
      a_fd = a
      do j = 1, n
        do ii = 1, m
          a_fd(ii, j) = a(ii, j) + h * ad(ii, j)
        end do
      end do
      call sgesdd(jobz, m, n, a_fd, lda, s_p, u, ldu, vt, ldvt, work, lwork, iwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: SGESDD (+h) info = ', info_fd
        stop 1
      end if
      a_fd = a
      do j = 1, n
        do ii = 1, m
          a_fd(ii, j) = a(ii, j) - h * ad(ii, j)
        end do
      end do
      call sgesdd(jobz, m, n, a_fd, lda, s_m, u, ldu, vt, ldvt, work, lwork, iwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: SGESDD (-h) info = ', info_fd
        stop 1
      end if
      abs_err = abs((s_p(i) - s_m(i)) / (2.0 * h) - sd(i))
      abs_ref = max(abs(sd(i)), abs((s_p(i) - s_m(i)) / (2.0 * h)), 1.0e-6)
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
end program test_sgesdd_d
