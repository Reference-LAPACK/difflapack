! Vector forward: CGESDD_DV vs central FD on singular values per direction.
!
!  Same data and FD hygiene as test_cgesdd (diagonal-dominant A, separated σ).
!  dσ uses double-precision ZGESDD FD on promoted A ± h·Ad (JOBZ='N'), per direction.
program test_cgesdd_dv
  implicit none

  integer, parameter :: lda = 9, nmax = 8, ldu = 9, ldvt = 8, kmax = 5, ndir = 2
  integer, parameter :: liwork = 8 * nmax
  integer, parameter :: lrwork = 5 * lda * lda + 5 * lda + 128
  real, parameter :: fail_tol = 9.0e-2

  character, parameter :: jobz = 'S'

  external :: cgesdd, cgesdd_dv, zgesdd
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, lwork, lwork_z, i, j, idir, ii, icase, m, n, k, lds, iseed(4)
  integer :: iwork(liwork)
  integer :: iwork_z(liwork)
  real :: rwork(lrwork)
  complex :: a(lda, nmax), ad(ndir, lda, nmax)
  real :: s(kmax), sd(ndir, kmax), fd_est
  complex :: u(ldu, kmax), du(ndir, ldu, kmax), vt(ldvt, nmax), dvt(ndir, ldvt, nmax)
  complex, allocatable :: work(:)
  complex*16, allocatable :: wkz(:)
  complex*16 :: az(lda, nmax), adz(lda, nmax), afdz(lda, nmax)
  complex*16 :: uz(1, 1), vtz(1, 1)
  double precision :: spz(kmax), smz(kmax), rwkz(lrwork), h8
  real :: rval(1), rval2(1), abs_err, abs_ref, max_rel, fd_sp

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
    lds = k

    iseed = (/3924, MOD(1856+(411 + icase)*7, 4096), MOD(414+(411 + icase)*13, 4096), 2*MOD(1151+(411 + icase)*19, 2048)+1/)

    a = (0.0e0, 0.0e0)
    do j = 1, k
      a(j, j) = cmplx(3.0e0**real(j), 0.04e0 * real(j))
    end do
    do j = 1, n
      do i = 1, m
        if (i /= j) then
          call slarnv(1, iseed, 1, rval)
          call slarnv(1, iseed, 1, rval2)
          a(i, j) = cmplx((rval(1) - 0.5e0) * 3.0e-2, (rval2(1) - 0.5e0) * 3.0e-2)
        end if
      end do
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, m
          call slarnv(1, iseed, 1, rval)
          call slarnv(1, iseed, 1, rval2)
          ad(idir, i, j) = cmplx((rval(1) - 0.5e0) * 0.15e0, (rval2(1) - 0.5e0) * 0.15e0)
        end do
      end do
    end do

    call cgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info)
    lwork = int(real(work(1)))
    deallocate (work)
    allocate (work(lwork))

    call cgesdd_dv(jobz, m, n, lda, nmax, lds, a, ad, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, rwork, iwork, info, ndir)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values (CGESDD_DV)', icase
      deallocate (work)
      allocate (work(1))
      cycle
    end if
    if (info /= 0) then
      print *, 'FAIL: CGESDD_DV info = ', info, ' icase = ', icase
      stop 1
    end if

    do j = 1, n
      do i = 1, m
        az(i, j) = dcmplx(dble(real(a(i, j))), dble(aimag(a(i, j))))
      end do
    end do
    h8 = 5.0d-7
    allocate (wkz(1))
    call zgesdd('N', m, n, az, lda, spz, uz, 1, vtz, 1, wkz, -1, rwkz, iwork_z, info_fd)
    if (info_fd /= 0) stop 1
    lwork_z = int(dble(wkz(1)))
    deallocate (wkz)
    allocate (wkz(lwork_z))

    max_rel = 0.0e0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, m
          adz(i, j) = dcmplx(dble(real(ad(idir, i, j))), dble(aimag(ad(idir, i, j))))
        end do
      end do
      afdz = az
      do j = 1, n
        do ii = 1, m
          afdz(ii, j) = az(ii, j) + h8 * adz(ii, j)
        end do
      end do
      wkz = (0.0d0, 0.0d0)
      rwkz = 0.0d0
      iwork_z = 0
      call zgesdd('N', m, n, afdz, lda, spz, uz, 1, vtz, 1, wkz, lwork_z, rwkz, iwork_z, info_fd)
      if (info_fd /= 0) stop 1
      afdz = az
      do j = 1, n
        do ii = 1, m
          afdz(ii, j) = az(ii, j) - h8 * adz(ii, j)
        end do
      end do
      wkz = (0.0d0, 0.0d0)
      rwkz = 0.0d0
      iwork_z = 0
      call zgesdd('N', m, n, afdz, lda, smz, uz, 1, vtz, 1, wkz, lwork_z, rwkz, iwork_z, info_fd)
      if (info_fd /= 0) stop 1
      do i = 1, k
        fd_sp = real((spz(i) - smz(i)) / (2.0d0 * h8))
        fd_est = abs(fd_sp)
        abs_err = abs(fd_sp - sd(idir, i))
        abs_ref = max(abs(sd(idir, i)), fd_est, 1.0e-5 * s(1), 1.0e-6)
        max_rel = max(max_rel, abs_err / abs_ref)
      end do
    end do
    deallocate (wkz)

    print *, 'icase, Max rel error (dS vs FD, all dirs): ', icase, max_rel
    if (max_rel > fail_tol) then
      print *, 'FAIL: singular value tangent icase = ', icase
      stop 1
    end if

    deallocate (work)
    allocate (work(1))
  end do

  deallocate (work)
  print *, 'PASS.'
end program test_cgesdd_dv
