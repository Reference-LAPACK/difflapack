! Vector forward: DGESDD_DV vs central FD on singular values per direction.
program test_dgesdd_dv
  implicit none

  integer, parameter :: m = 9, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  integer, parameter :: liwork = 8 * max(m, n)
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 5.0d-5

  character, parameter :: jobz = 'S'

  external :: dgesdd, dgesdd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, lwork, i, j, idir, iseed(4)
  integer :: iwork(liwork)
  double precision :: a(lda, n), ad(ndir, lda, n), a_fd(lda, n)
  double precision :: s(lds), sd(ndir, lds), s_p(k), s_m(k)
  double precision :: u(ldu, k), du(ndir, ldu, k), vt(ldvt, n), dvt(ndir, ldvt, n)
  double precision, allocatable :: work(:)
  double precision :: rval(1), abs_err, abs_ref, rel_err, max_rel

  iseed = (/1400, 627, 1995, 3823/)
  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      a(i, j) = (rval(1) - 0.5d0) * 0.4d0
    end do
    a(j, j) = a(j, j) + dble(j)
  end do

  do idir = 1, ndir
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        ad(idir, i, j) = (rval(1) - 0.5d0) * 0.2d0
      end do
    end do
  end do

  allocate (work(1))
  call dgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, iwork, info)
  lwork = int(work(1))
  deallocate (work)
  allocate (work(lwork))

  call dgesdd_dv(jobz, m, n, lda, n, lds, a, ad, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, iwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values (DGESDD_DV)'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: DGESDD_DV info = ', info
    stop 1
  end if

  max_rel = 0.0d0
  do idir = 1, ndir
    do i = 1, k
      a_fd = a + h * ad(idir, :, :)
      call dgesdd(jobz, m, n, a_fd, lda, s_p, u, ldu, vt, ldvt, work, lwork, iwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: DGESDD (+h) info = ', info_fd
        stop 1
      end if
      a_fd = a - h * ad(idir, :, :)
      call dgesdd(jobz, m, n, a_fd, lda, s_m, u, ldu, vt, ldvt, work, lwork, iwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: DGESDD (-h) info = ', info_fd
        stop 1
      end if
      abs_err = abs((s_p(i) - s_m(i)) / (2.0d0 * h) - sd(idir, i))
      abs_ref = max(abs(sd(idir, i)), abs((s_p(i) - s_m(i)) / (2.0d0 * h)), 1.0d-12)
      rel_err = abs_err / abs_ref
      max_rel = max(max_rel, rel_err)
    end do
  end do

  print *, 'Max rel error (dS vs FD, all dirs): ', max_rel
  if (max_rel > fail_tol) then
    print *, 'FAIL: singular value tangents (vector)'
    stop 1
  end if
  print *, 'PASS.'
end program test_dgesdd_dv
