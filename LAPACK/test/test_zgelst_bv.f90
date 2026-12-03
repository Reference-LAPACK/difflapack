! Test ZGELST_BV: validate vector-reverse adjoints via VJP vs central finite differences.
program test_zgelst_bv
  implicit none
  call run_test('N', 8, 5, 2, 3, 'Case 1: N, m>n (overdetermined)')
  call run_test('N', 5, 8, 2, 3, 'Case 2: N, m<n (underdetermined)')
  call run_test('C', 8, 5, 2, 3, 'Case 3: C, m>n')
  call run_test('C', 5, 8, 2, 3, 'Case 4: C, m<n')
  write (*, '(1x,a)') 'All tests completed successfully.'
contains
  subroutine run_test(trans, m, n, nrhs, ndir, label)
    character(1), intent(in) :: trans
    integer, intent(in) :: m, n, nrhs, ndir
    character(*), intent(in) :: label

    external :: zgelst, zgelst_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

    double precision, parameter :: hh = 1.0d-6
    integer :: sol_dim, mn, lda_v, ldb_v
    integer :: info, info_fd, idir, i, j, lwk
    integer :: iseed(4)
    double precision :: rval(1)
    complex*16 :: wq(1)
    complex*16, allocatable :: work(:)

    complex*16, allocatable :: a_orig(:,:), b_orig(:,:)
    complex*16, allocatable :: xbar_all(:,:,:)
    complex*16, allocatable :: a_bv(:,:), b_bv(:,:)
    complex*16, allocatable :: adb_bv(:,:,:), bdb_bv(:,:,:)
    complex*16, allocatable :: a_dir(:,:), b_dir(:,:)
    complex*16, allocatable :: a_plus(:,:), b_plus(:,:)
    complex*16, allocatable :: a_minus(:,:), b_minus(:,:)
    double precision :: vjp_ad, vjp_fd, j_plus, j_minus
    double precision :: max_err, abs_error, abs_reference, relative_error

    mn = max(m, n)
    lda_v = m; ldb_v = mn
    if (trans == 'N' .or. trans == 'n') then
      sol_dim = n
    else
      sol_dim = m
    end if

    allocate(a_orig(lda_v, n), b_orig(ldb_v, nrhs))
    allocate(xbar_all(ndir, sol_dim, nrhs))
    allocate(a_bv(lda_v, n), b_bv(ldb_v, nrhs))
    allocate(adb_bv(ndir, lda_v, n), bdb_bv(ndir, ldb_v, nrhs))
    allocate(a_dir(lda_v, n), b_dir(ldb_v, nrhs))
    allocate(a_plus(lda_v, n), b_plus(ldb_v, nrhs))
    allocate(a_minus(lda_v, n), b_minus(ldb_v, nrhs))

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') label
    write (*, '(1x,a)') '========================================'

    iseed = (/2903, 523, 187, 2787/)
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = rval(1) * 2.0d0 - (1.0d0,0.0d0)
      end do
    end do
    do j = 1, min(m, n)
      a_orig(j, j) = a_orig(j, j) + cmplx(dble(mn), 0.0d0)
    end do
    b_orig = (0.0d0,0.0d0)
    do j = 1, nrhs
      do i = 1, mn
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0d0 - (1.0d0,0.0d0)
      end do
    end do

    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, sol_dim
          call dlarnv(1, iseed, 1, rval)
          xbar_all(idir, i, j) = rval(1) * 2.0d0 - (1.0d0,0.0d0)
        end do
      end do
    end do

    a_bv = a_orig; b_bv = b_orig
    bdb_bv = (0.0d0,0.0d0)
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, sol_dim
          bdb_bv(idir, i, j) = xbar_all(idir, i, j)
        end do
      end do
    end do
    call zgelst_bv(trans, m, n, nrhs, a_bv, adb_bv, &
                  lda_v, b_bv, bdb_bv, ldb_v, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: ZGELST_BV returned info = ', info
      stop 1
    end if

    call zgelst(trans, m, n, nrhs, a_plus, lda_v, &
                b_plus, ldb_v, wq, -1, info_fd)
    lwk = max(1, nint(dble(wq(1))))

    max_err = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, m
          call dlarnv(1, iseed, 1, rval)
          a_dir(i, j) = rval(1) * 2.0d0 - (1.0d0,0.0d0)
        end do
      end do
      b_dir = (0.0d0,0.0d0)
      do j = 1, nrhs
        do i = 1, mn
          call dlarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0d0 - (1.0d0,0.0d0)
        end do
      end do

      vjp_ad = 0.0d0
      do j = 1, n
        do i = 1, m
          vjp_ad = vjp_ad + adb_bv(idir, i, j) * a_dir(i, j)
        end do
      end do
      do j = 1, nrhs
        do i = 1, mn
          vjp_ad = vjp_ad + bdb_bv(idir, i, j) * b_dir(i, j)
        end do
      end do

      a_plus = a_orig + hh * a_dir
      b_plus = b_orig + hh * b_dir
      allocate(work(lwk))
      call zgelst(trans, m, n, nrhs, a_plus, lda_v, &
                  b_plus, ldb_v, work, lwk, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZGELST (+h) info = ', info_fd
        stop 0
      end if
      j_plus = 0.0d0
      do j = 1, nrhs
        do i = 1, sol_dim
          j_plus = j_plus + b_plus(i, j) * xbar_all(idir, i, j)
        end do
      end do

      a_minus = a_orig - hh * a_dir
      b_minus = b_orig - hh * b_dir
      allocate(work(lwk))
      call zgelst(trans, m, n, nrhs, a_minus, lda_v, &
                  b_minus, ldb_v, work, lwk, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZGELST (-h) info = ', info_fd
        stop 0
      end if
      j_minus = 0.0d0
      do j = 1, nrhs
        do i = 1, sol_dim
          j_minus = j_minus + b_minus(i, j) * xbar_all(idir, i, j)
        end do
      end do

      vjp_fd = (j_plus - j_minus) / (2.0d0 * hh)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      relative_error = abs_error / abs_reference
      max_err = max(max_err, relative_error)
      if (relative_error > 1.0d-3) then
        write (*, *) 'FAIL: VJP mismatch dir=', idir, ' rel_err=', relative_error
        stop 1
      end if
    end do

    write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', max_err

    deallocate(a_orig, b_orig, xbar_all, a_bv, b_bv, adb_bv, bdb_bv)
    deallocate(a_dir, b_dir, a_plus, a_minus, b_plus, b_minus)
  end subroutine
end program test_zgelst_bv
