! Vector forward: SGESVD_DV vs central FD on singular values per direction.
program test_sgesvd_dv
  implicit none

  integer, parameter :: m = 9, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  real, parameter :: h = 5.0e-3
  ! SP central FD on σ vs analytic dσ can exceed a few % when h is small enough to avoid truncation
  ! but large enough for stable SVD; compare in double precision.
  double precision, parameter :: fail_tol = 9.0d-2

  character, parameter :: jobu = 'S', jobvt = 'S'

  external :: sgesvd, sgesvd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, lwork, i, idir, iseed(4)
  integer :: j
  real :: a(lda, n), ad(ndir, lda, n), a_fd(lda, n)
  real :: s(lds), sd(ndir, lds), s_p(k), s_m(k)
  real :: u(ldu, k), du(ndir, ldu, k), vt(ldvt, n), dvt(ndir, ldvt, n)
  real, allocatable :: work(:)
  real :: rval(1)
  double precision :: abs_err, abs_ref, rel_err, max_rel, fd_i, sd_i

  iseed = (/1812, 3863, 3984, 3561/)
  do j = 1, n
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      a(i, j) = (rval(1) - 0.5) * 0.4
    end do
    a(j, j) = a(j, j) + real(j)
  end do

  do idir = 1, ndir
    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        ad(idir, i, j) = (rval(1) - 0.5) * 0.2
      end do
    end do
  end do

  allocate (work(1))
  call sgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, info)
  lwork = int(work(1))
  deallocate (work)
  allocate (work(lwork))

  call sgesvd_dv(jobu, jobvt, m, n, lda, n, lds, a, ad, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values (SGESVD_DV)'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: SGESVD_DV info = ', info
    stop 1
  end if

  max_rel = 0.0d0
  do idir = 1, ndir
    do i = 1, k
      a_fd = a + h * ad(idir, :, :)
      call sgesvd(jobu, jobvt, m, n, a_fd, lda, s_p, u, ldu, vt, ldvt, work, lwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: SGESVD (+h) info = ', info_fd
        stop 1
      end if
      a_fd = a - h * ad(idir, :, :)
      call sgesvd(jobu, jobvt, m, n, a_fd, lda, s_m, u, ldu, vt, ldvt, work, lwork, info_fd)
      if (info_fd /= 0) then
        print *, 'FAIL: SGESVD (-h) info = ', info_fd
        stop 1
      end if
      fd_i = dble(s_p(i) - s_m(i)) / (2.0d0 * dble(h))
      sd_i = dble(sd(idir, i))
      abs_err = abs(fd_i - sd_i)
      abs_ref = max(abs(sd_i), abs(fd_i), 1.0d-5)
      rel_err = abs_err / abs_ref
      max_rel = max(max_rel, rel_err)
    end do
  end do

  print *, 'Max rel error (dS vs FD, all dirs): ', real(max_rel)
  if (max_rel > fail_tol) then
    print *, 'FAIL: singular value tangents (vector)'
    stop 1
  end if
  print *, 'PASS.'
end program test_sgesvd_dv
