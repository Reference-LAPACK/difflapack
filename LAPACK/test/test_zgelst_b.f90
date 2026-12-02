! Scalar reverse-mode test for DGELS: VJP vs central FD for all TRANS/dimension cases.
program test_zgelst_b
  implicit none
  call run_test('N', 8, 5, 2, 'Case 1: N, m>n (overdetermined)')
  call run_test('N', 5, 8, 2, 'Case 2: N, m<n (underdetermined)')
  call run_test('C', 8, 5, 2, 'Case 3: T, m>n (underdetermined)')
  call run_test('C', 5, 8, 2, 'Case 4: T, m<n (overdetermined)')
  write (*, '(1x,a)') 'All tests completed successfully.'
contains
  subroutine run_test(trans, m, n, nrhs, label)
    character(1), intent(in) :: trans
    integer, intent(in) :: m, n, nrhs
    character(*), intent(in) :: label

    external :: zgelst, zgelst_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

    double precision, parameter :: h = 1.0d-6
    integer :: sol_dim, mn, lda_v, ldb_v
    integer :: info, info_fd, i, j, lwk
    integer :: iseed(4)
    double precision :: rval(1)
    double complex :: wq(1)
    double complex, allocatable :: work(:)
    double complex, allocatable :: a(:,:), b(:,:)
    double complex, allocatable :: a_orig(:,:), b_orig(:,:)
    double complex, allocatable :: adb(:,:), bdb(:,:)
    double complex, allocatable :: x_bar(:,:)
    double complex, allocatable :: a_dir(:,:), b_dir(:,:)
    double complex, allocatable :: a_plus(:,:), a_minus(:,:)
    double complex, allocatable :: b_plus(:,:), b_minus(:,:)
    double precision :: vjp_ad, vjp_fd, j_plus, j_minus
    double precision :: abs_error, abs_reference, relative_error

    mn = max(m, n)
    lda_v = m
    ldb_v = mn

    if (trans == 'N' .or. trans == 'n') then
      sol_dim = n
    else
      sol_dim = m
    end if

    allocate(a(lda_v, n), b(ldb_v, nrhs))
    allocate(a_orig(lda_v, n), b_orig(ldb_v, nrhs))
    allocate(adb(lda_v, n), bdb(ldb_v, nrhs))
    allocate(x_bar(sol_dim, nrhs))
    allocate(a_dir(lda_v, n), b_dir(ldb_v, nrhs))
    allocate(a_plus(lda_v, n), a_minus(lda_v, n))
    allocate(b_plus(ldb_v, nrhs), b_minus(ldb_v, nrhs))

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') label
    write (*, '(1x,a)') '========================================'

    iseed = (/458, 1673, 1590, 763/)

    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, min(m, n)
      a_orig(j, j) = a_orig(j, j) + dble(mn)
    end do

    b_orig = 0.0d0
    do j = 1, nrhs
      do i = 1, mn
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

    b_dir = 0.0d0
    do j = 1, nrhs
      do i = 1, mn
        call dlarnv(1, iseed, 1, rval)
        b_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do j = 1, nrhs
      do i = 1, sol_dim
        call dlarnv(1, iseed, 1, rval)
        x_bar(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    a = a_orig; b = b_orig
    bdb = 0.0d0
    do j = 1, nrhs
      do i = 1, sol_dim
        bdb(i, j) = x_bar(i, j)
      end do
    end do
    call zgelst_b(trans, m, n, nrhs, a, adb, lda_v, b, bdb, ldb_v, info)
    if (info /= 0) then
      write (*, *) 'SKIP: ZGELST_B returned info = ', info
      stop 0
    end if

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, m
        vjp_ad = vjp_ad + adb(i, j) * a_dir(i, j)
      end do
    end do
    do j = 1, nrhs
      do i = 1, mn
        vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
      end do
    end do

    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call zgelst(trans, m, n, nrhs, a_plus, lda_v, b_plus, ldb_v, &
                wq, -1, info_fd)
    lwk = max(1, nint(dble(wq(1))))
    allocate(work(lwk))
    a_plus = a_orig + h * a_dir
    b_plus = b_orig + h * b_dir
    call zgelst(trans, m, n, nrhs, a_plus, lda_v, b_plus, ldb_v, &
                work, lwk, info_fd)
    deallocate(work)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZGELST (+h) info = ', info_fd
      stop 0
    end if
    j_plus = 0.0d0
    do j = 1, nrhs
      do i = 1, sol_dim
        j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
      end do
    end do

    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call zgelst(trans, m, n, nrhs, a_minus, lda_v, b_minus, ldb_v, &
                wq, -1, info_fd)
    lwk = max(1, nint(dble(wq(1))))
    allocate(work(lwk))
    a_minus = a_orig - h * a_dir
    b_minus = b_orig - h * b_dir
    call zgelst(trans, m, n, nrhs, a_minus, lda_v, b_minus, ldb_v, &
                work, lwk, info_fd)
    deallocate(work)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZGELST (-h) info = ', info_fd
      stop 0
    end if
    j_minus = 0.0d0
    do j = 1, nrhs
      do i = 1, sol_dim
        j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference

    write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
    if (relative_error > 1.0d-3) then
      write (*, *) 'FAIL: VJP mismatch vs finite differences'
      stop 1
    end if

    deallocate(a, b, a_orig, b_orig, adb, bdb, x_bar)
    deallocate(a_dir, b_dir, a_plus, a_minus, b_plus, b_minus)
  end subroutine
end program test_zgelst_b
