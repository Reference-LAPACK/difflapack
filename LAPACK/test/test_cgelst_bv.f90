! Test CGELST_BV: compare vector-reverse adjoints against scalar CGELST_B for all cases.
program test_cgelst_bv
  implicit none
  call run_test('N', 8, 5, 2, 3, 'Case 1: N, m>n (overdetermined)')
  call run_test('N', 5, 8, 2, 3, 'Case 2: N, m<n (underdetermined)')
  call run_test('C', 8, 5, 2, 3, 'Case 3: T, m>n (underdetermined)')
  call run_test('C', 5, 8, 2, 3, 'Case 4: T, m<n (overdetermined)')
  write (*, '(1x,a)') 'All tests completed successfully.'
contains
  subroutine run_test(trans, m, n, nrhs, ndir, label)
    character(1), intent(in) :: trans
    integer, intent(in) :: m, n, nrhs, ndir
    character(*), intent(in) :: label

    external :: cgelst_b, cgelst_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

    integer :: sol_dim, mn, lda_v, ldb_v
    integer :: info, idir, i, j
    integer :: iseed(4)
    real :: rval(1)

    complex, allocatable :: a_orig(:,:), b_orig(:,:)
    complex, allocatable :: xbar_all(:,:,:)
    complex, allocatable :: a_bv(:,:), b_bv(:,:)
    complex, allocatable :: adb_bv(:,:,:), bdb_bv(:,:,:)
    complex, allocatable :: a_ref(:,:), b_ref(:,:)
    complex, allocatable :: adb_ref(:,:), bdb_ref(:,:)
    real :: max_err, rel_err, ref_val, bv_val

    mn = max(m, n)
    lda_v = m
    ldb_v = mn
    if (trans == 'N' .or. trans == 'n') then
      sol_dim = n
    else
      sol_dim = m
    end if

    allocate(a_orig(lda_v, n), b_orig(ldb_v, nrhs))
    allocate(xbar_all(ndir, sol_dim, nrhs))
    allocate(a_bv(lda_v, n), b_bv(ldb_v, nrhs))
    allocate(adb_bv(ndir, lda_v, n), bdb_bv(ndir, ldb_v, nrhs))
    allocate(a_ref(lda_v, n), b_ref(ldb_v, nrhs))
    allocate(adb_ref(lda_v, n), bdb_ref(ldb_v, nrhs))

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') label
    write (*, '(1x,a)') '========================================'

    iseed = (/1449, 3535, 3087, 3583/)

    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, min(m, n)
      a_orig(j, j) = a_orig(j, j) + dble(mn)
    end do

    b_orig = 0.0e0
    do j = 1, nrhs
      do i = 1, mn
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, sol_dim
          call slarnv(1, iseed, 1, rval)
          xbar_all(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
    end do

    a_bv = a_orig; b_bv = b_orig
    bdb_bv = 0.0e0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, sol_dim
          bdb_bv(idir, i, j) = xbar_all(idir, i, j)
        end do
      end do
    end do
    call cgelst_bv(trans, m, n, nrhs, a_bv, adb_bv, lda_v, b_bv, bdb_bv, &
                  ldb_v, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: CGELST_BV returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do idir = 1, ndir
      a_ref = a_orig; b_ref = b_orig
      bdb_ref = 0.0e0
      do j = 1, nrhs
        do i = 1, sol_dim
          bdb_ref(i, j) = xbar_all(idir, i, j)
        end do
      end do

      call cgelst_b(trans, m, n, nrhs, a_ref, adb_ref, lda_v, b_ref, &
                    bdb_ref, ldb_v, info)
      if (info /= 0) then
        write (*, *) 'ERROR: CGELST_B returned info = ', info, ' for dir ', idir
        stop 1
      end if

      do j = 1, n
        do i = 1, m
          ref_val = adb_ref(i, j)
          bv_val = adb_bv(idir, i, j)
          if (abs(ref_val) > 1.0e-6) then
            rel_err = abs(bv_val - ref_val) / abs(ref_val)
          else
            rel_err = abs(bv_val - ref_val)
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 1.0e-6) then
            write (*, *) 'FAIL adb: dir=', idir, ' (i,j)=', i, j, &
                         ' rel_err=', rel_err
            stop 1
          end if
        end do
      end do

      do j = 1, nrhs
        do i = 1, mn
          ref_val = bdb_ref(i, j)
          bv_val = bdb_bv(idir, i, j)
          if (abs(ref_val) > 1.0e-6) then
            rel_err = abs(bv_val - ref_val) / abs(ref_val)
          else
            rel_err = abs(bv_val - ref_val)
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 1.0e-6) then
            write (*, *) 'FAIL bdb: dir=', idir, ' (i,j)=', i, j, &
                         ' rel_err=', rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (BV vs B): ', max_err

    deallocate(a_orig, b_orig, xbar_all, a_bv, b_bv, adb_bv, bdb_bv)
    deallocate(a_ref, b_ref, adb_ref, bdb_ref)
  end subroutine
end program test_cgelst_bv
