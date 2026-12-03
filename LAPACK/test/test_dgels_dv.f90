! Test DGELS_DV: validate vector-forward tangents against central finite differences.
program test_dgels_dv
  implicit none
  call run_test('N', 8, 5, 2, 3, 'Case 1: N, m>n (overdetermined)')
  call run_test('N', 5, 8, 2, 3, 'Case 2: N, m<n (underdetermined)')
  call run_test('T', 8, 5, 2, 3, 'Case 3: T, m>n (underdetermined)')
  call run_test('T', 5, 8, 2, 3, 'Case 4: T, m<n (overdetermined)')
  write (*, '(1x,a)') 'All tests completed successfully.'
contains
  subroutine run_test(trans, m, n, nrhs, ndir, label)
    character(1), intent(in) :: trans
    integer, intent(in) :: m, n, nrhs, ndir
    character(*), intent(in) :: label

    external :: dgels, dgels_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

    double precision, parameter :: h = 1.0d-6
    integer :: sol_dim, mn, lda_v, ldb_v
    integer :: info, info_fd, idir, i, j, lwk
    integer :: iseed(4)
    double precision :: rval(1), wq(1)
    double precision, allocatable :: work(:)

    double precision, allocatable :: a_orig(:,:), b_orig(:,:)
    double precision, allocatable :: ad_all(:,:,:), bd_all(:,:,:)
    double precision, allocatable :: a_dv(:,:), b_dv(:,:)
    double precision, allocatable :: ad_dv(:,:,:), bd_dv(:,:,:)
    double precision, allocatable :: a_plus(:,:), b_plus(:,:)
    double precision, allocatable :: a_minus(:,:), b_minus(:,:)
    double precision :: max_err, rel_err, central_diff

    mn = max(m, n)
    lda_v = m
    ldb_v = mn
    if (trans == 'N' .or. trans == 'n') then
      sol_dim = n
    else
      sol_dim = m
    end if

    allocate(a_orig(lda_v, n), b_orig(ldb_v, nrhs))
    allocate(ad_all(ndir, lda_v, n), bd_all(ndir, ldb_v, nrhs))
    allocate(a_dv(lda_v, n), b_dv(ldb_v, nrhs))
    allocate(ad_dv(ndir, lda_v, n), bd_dv(ndir, ldb_v, nrhs))
    allocate(a_plus(lda_v, n), b_plus(ldb_v, nrhs))
    allocate(a_minus(lda_v, n), b_minus(ldb_v, nrhs))

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') label
    write (*, '(1x,a)') '========================================'

    iseed = (/3194, 1596, 1580, 3963/)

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

    ad_all = 0.0d0
    bd_all = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, m
          call dlarnv(1, iseed, 1, rval)
          ad_all(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
      do j = 1, nrhs
        do i = 1, mn
          call dlarnv(1, iseed, 1, rval)
          bd_all(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
    end do

    a_dv = a_orig; b_dv = b_orig
    ad_dv = ad_all; bd_dv = bd_all
    call dgels_dv(trans, m, n, nrhs, a_dv, ad_dv, lda_v, b_dv, bd_dv, &
                  ldb_v, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: DGELS_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    call dgels(trans, m, n, nrhs, a_plus, lda_v, b_plus, ldb_v, &
                wq, -1, info_fd)
    lwk = max(1, nint(wq(1)))

    do idir = 1, ndir
      do j = 1, n
        do i = 1, m
          a_plus(i, j) = a_orig(i, j) + h * ad_all(idir, i, j)
        end do
      end do
      do j = 1, nrhs
        do i = 1, ldb_v
          b_plus(i, j) = b_orig(i, j) + h * bd_all(idir, i, j)
        end do
      end do

      allocate(work(lwk))
      call dgels(trans, m, n, nrhs, a_plus, lda_v, b_plus, ldb_v, &
                  work, lwk, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DGELS (+h) info = ', info_fd
        stop 0
      end if

      do j = 1, n
        do i = 1, m
          a_minus(i, j) = a_orig(i, j) - h * ad_all(idir, i, j)
        end do
      end do
      do j = 1, nrhs
        do i = 1, ldb_v
          b_minus(i, j) = b_orig(i, j) - h * bd_all(idir, i, j)
        end do
      end do
      allocate(work(lwk))
      call dgels(trans, m, n, nrhs, a_minus, lda_v, b_minus, ldb_v, &
                  work, lwk, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DGELS (-h) info = ', info_fd
        stop 0
      end if

      do j = 1, nrhs
        do i = 1, sol_dim
          central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0d0 * h)
          if (abs(bd_dv(idir, i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - bd_dv(idir, i, j)) / abs(bd_dv(idir, i, j))
          else
            rel_err = abs(central_diff - bd_dv(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) then
            write (*, *) 'FAIL: dir=', idir, ' (i,j)=', i, j, &
                         ' rel_err=', rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (FD): ', max_err

    deallocate(a_orig, b_orig, ad_all, bd_all, a_dv, b_dv, ad_dv, bd_dv)
    deallocate(a_plus, a_minus, b_plus, b_minus)
  end subroutine
end program test_dgels_dv
