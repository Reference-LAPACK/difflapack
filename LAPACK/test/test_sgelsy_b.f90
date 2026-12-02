! Scalar reverse-mode test for SGELSY: VJP vs central FD.
! J = sum_ij X_ij * Xbar_ij
program test_sgelsy_b
  implicit none

  external :: sgelsy, sgelsy_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: m = 8, n = 5, nrhs = 2, lda = m, ldb = m
  real, parameter :: h = 1.0e-3
  integer, parameter :: k = min(m, n)

  integer :: info, info_fd, i, j, lwk, rank, rank_fd
  integer :: iseed(4)
  real :: rval(1), wq(1), rcond
  real, allocatable :: work(:)

  real :: a(lda, n), b(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: adb(lda, n), bdb(ldb, nrhs)
  real :: x_bar(n, nrhs)
  integer :: jpvt(n), jpvt_fd(n)

  real :: a_dir(lda, n), b_dir(ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGELSY_B (reverse pivoted QR LS)'
  write (*, '(1x,a)') '========================================'

  iseed = (/3378, 1968, 1927, 745/)

  do j = 1, n
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      a_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do
  do j = 1, min(m, n)
    a_orig(j, j) = a_orig(j, j) + real(m)
  end do

  do j = 1, nrhs
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  do j = 1, n
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  do j = 1, nrhs
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  do j = 1, nrhs
    do i = 1, n
      call slarnv(1, iseed, 1, rval)
      x_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  rcond = -1.0e0

  ! SGELSY_B: set up cotangents
  a = a_orig
  b = b_orig
  do j = 1, nrhs
    do i = 1, n
      bdb(i, j) = x_bar(i, j)
    end do
    do i = n + 1, m
      bdb(i, j) = 0.0e0
    end do
  end do
  jpvt = 0
  call sgelsy_b(m, n, nrhs, a, adb, lda, b, bdb, ldb, jpvt, rcond, rank, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGELSY_B returned info = ', info
    stop 0
  end if

  ! VJP = <A_bar, dA> + <B_bar, dB>
  vjp_ad = 0.0e0
  do j = 1, n
    do i = 1, m
      vjp_ad = vjp_ad + adb(i, j) * a_dir(i, j)
    end do
  end do
  do j = 1, nrhs
    do i = 1, m
      vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
    end do
  end do

  ! FD + perturbation
  a_plus = a_orig + h * a_dir
  b_plus = b_orig + h * b_dir
  jpvt_fd = 0
  call sgelsy(m, n, nrhs, a_plus, lda, b_plus, ldb, jpvt_fd, rcond, rank_fd, &
              wq, -1, info_fd)
  lwk = max(1, nint(wq(1)))
  allocate(work(lwk))
  a_plus = a_orig + h * a_dir
  b_plus = b_orig + h * b_dir
  jpvt_fd = 0
  call sgelsy(m, n, nrhs, a_plus, lda, b_plus, ldb, jpvt_fd, rcond, rank_fd, &
              work, lwk, info_fd)
  deallocate(work)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGELSY (+h) info = ', info_fd
    stop 0
  end if
  j_plus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
    end do
  end do

  ! FD - perturbation
  a_minus = a_orig - h * a_dir
  b_minus = b_orig - h * b_dir
  jpvt_fd = 0
  call sgelsy(m, n, nrhs, a_minus, lda, b_minus, ldb, jpvt_fd, rcond, rank_fd, &
              wq, -1, info_fd)
  lwk = max(1, nint(wq(1)))
  allocate(work(lwk))
  a_minus = a_orig - h * a_dir
  b_minus = b_orig - h * b_dir
  jpvt_fd = 0
  call sgelsy(m, n, nrhs, a_minus, lda, b_minus, ldb, jpvt_fd, rcond, rank_fd, &
              work, lwk, info_fd)
  deallocate(work)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: SGELSY (-h) info = ', info_fd
    stop 0
  end if
  j_minus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
    end do
  end do

  vjp_fd = (j_plus - j_minus) / (2.0e0 * h)

  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-5)
  relative_error = abs_error / abs_reference

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
  if (relative_error > 1.0e-1) then
    write (*, *) 'FAIL: VJP mismatch vs finite differences'
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
end program test_sgelsy_b
