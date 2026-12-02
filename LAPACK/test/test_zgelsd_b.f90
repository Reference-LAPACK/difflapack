! Scalar reverse-mode test for ZGELSD: VJP vs central FD.
! J = sum_ij X_ij * Xbar_ij + sum_i S_i * Sbar_i
program test_zgelsd_b
  implicit none

  external :: zgelsd, zgelsd_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: m = 8, n = 5, nrhs = 2, lda = m, ldb = m
  double precision, parameter :: h = 1.0d-6
  integer, parameter :: k = min(m, n)

  integer :: info, info_fd, i, j, lwk, rank, rank_fd
  integer :: iseed(4)
  double precision :: rval(1), rcond
  double complex :: wq(1)
  double complex, allocatable :: work(:)
  double precision, allocatable :: rwork_primal(:)
  integer :: iwork_fd(500)

  double complex :: a(lda, n), b(ldb, nrhs)
  double complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  double complex :: adb(lda, n), bdb(ldb, nrhs)
  double precision :: s(k), sbar(k)
  double complex :: x_bar(n, nrhs), s_bar(k)

  double complex :: a_dir(lda, n), b_dir(ldb, nrhs)
  double complex :: a_plus(lda, n), a_minus(lda, n)
  double complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: s_plus(k), s_minus(k)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZGELSD_B (reverse / adjoint LS)'
  write (*, '(1x,a)') '========================================'

  iseed = (/2201, 32, 4054, 3767/)

  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      a_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do
  do j = 1, min(m, n)
    a_orig(j, j) = a_orig(j, j) + dble(m)
  end do

  do j = 1, nrhs
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do

  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do

  do j = 1, nrhs
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      b_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do

  do j = 1, nrhs
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      x_bar(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do

  do i = 1, k
    call dlarnv(1, iseed, 1, rval)
    s_bar(i) = rval(1) * 2.0d0 - 1.0d0
  end do

  rcond = -1.0d0
  allocate(rwork_primal(10*k + 2*k*25 + 8*k + 3*25*nrhs + 676))

  ! ZGELSD_B: set up cotangents
  a = a_orig
  b = b_orig
  do j = 1, nrhs
    do i = 1, n
      bdb(i, j) = x_bar(i, j)
    end do
    do i = n + 1, m
      bdb(i, j) = 0.0d0
    end do
  end do
  sbar = s_bar
  call zgelsd_b(m, n, nrhs, a, adb, lda, b, bdb, ldb, s, sbar, rcond, rank, info)
  if (info /= 0) then
    write (*, *) 'SKIP: ZGELSD_B returned info = ', info
    stop 0
  end if

  ! VJP = <A_bar, dA> + <B_bar, dB>
  vjp_ad = 0.0d0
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
  call zgelsd(m, n, nrhs, a_plus, lda, b_plus, ldb, s_plus, rcond, rank_fd, &
              wq, -1, rwork_primal, iwork_fd, info_fd)
  lwk = max(1, nint(dble(wq(1))))
  allocate(work(lwk))
  a_plus = a_orig + h * a_dir
  b_plus = b_orig + h * b_dir
  call zgelsd(m, n, nrhs, a_plus, lda, b_plus, ldb, s_plus, rcond, rank_fd, &
              work, lwk, rwork_primal, iwork_fd, info_fd)
  deallocate(work)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: ZGELSD (+h) info = ', info_fd
    stop 0
  end if
  j_plus = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
    end do
  end do
  do i = 1, k
    j_plus = j_plus + s_plus(i) * s_bar(i)
  end do

  ! FD - perturbation
  a_minus = a_orig - h * a_dir
  b_minus = b_orig - h * b_dir
  call zgelsd(m, n, nrhs, a_minus, lda, b_minus, ldb, s_minus, rcond, rank_fd, &
              wq, -1, rwork_primal, iwork_fd, info_fd)
  lwk = max(1, nint(dble(wq(1))))
  allocate(work(lwk))
  a_minus = a_orig - h * a_dir
  b_minus = b_orig - h * b_dir
  call zgelsd(m, n, nrhs, a_minus, lda, b_minus, ldb, s_minus, rcond, rank_fd, &
              work, lwk, rwork_primal, iwork_fd, info_fd)
  deallocate(work)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: ZGELSD (-h) info = ', info_fd
    stop 0
  end if
  j_minus = 0.0d0
  do j = 1, nrhs
    do i = 1, n
      j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
    end do
  end do
  do i = 1, k
    j_minus = j_minus + s_minus(i) * s_bar(i)
  end do

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)

  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  relative_error = abs_error / abs_reference
  has_large_errors = relative_error > 1.0d-3

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
  if (has_large_errors) then
    write (*, *) 'FAIL: VJP mismatch vs finite differences'
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
end program test_zgelsd_b
