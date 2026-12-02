! Test DGELST_DV: compare vector-forward tangents against scalar DGELST_D for all cases.
program test_dgelst_dv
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

    external :: dgelst_d, dgelst_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

    integer :: sol_dim, mn, lda_v, ldb_v
    integer :: info, idir, i, j
    integer :: iseed(4)
    double precision :: rval(1)

    double precision, allocatable :: a_orig(:,:), b_orig(:,:)
    double precision, allocatable :: ad_all(:,:,:), bd_all(:,:,:)
    double precision, allocatable :: a_dv(:,:), b_dv(:,:)
    double precision, allocatable :: ad_dv(:,:,:), bd_dv(:,:,:)
    double precision, allocatable :: a_ref(:,:), b_ref(:,:)
    double precision, allocatable :: ad_ref(:,:), bd_ref(:,:)
    double precision :: max_err, rel_err, ref_val, dv_val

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
    allocate(a_ref(lda_v, n), b_ref(ldb_v, nrhs))
    allocate(ad_ref(lda_v, n), bd_ref(ldb_v, nrhs))

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') label
    write (*, '(1x,a)') '========================================'

    iseed = (/1126, 941, 1621, 123/)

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
    call dgelst_dv(trans, m, n, nrhs, a_dv, ad_dv, lda_v, b_dv, bd_dv, &
                  ldb_v, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: DGELST_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do idir = 1, ndir
      a_ref = a_orig; b_ref = b_orig
      do j = 1, n
        do i = 1, m
          ad_ref(i, j) = ad_all(idir, i, j)
        end do
      end do
      bd_ref = 0.0d0
      do j = 1, nrhs
        do i = 1, mn
          bd_ref(i, j) = bd_all(idir, i, j)
        end do
      end do

      call dgelst_d(trans, m, n, nrhs, a_ref, ad_ref, lda_v, b_ref, bd_ref, &
                    ldb_v, info)
      if (info /= 0) then
        write (*, *) 'ERROR: DGELST_D returned info = ', info, ' for dir ', idir
        stop 1
      end if

      do j = 1, nrhs
        do i = 1, sol_dim
          ref_val = bd_ref(i, j)
          dv_val = bd_dv(idir, i, j)
          if (abs(ref_val) > 1.0d-10) then
            rel_err = abs(dv_val - ref_val) / abs(ref_val)
          else
            rel_err = abs(dv_val - ref_val)
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 1.0d-12) then
            write (*, *) 'FAIL: dir=', idir, ' (i,j)=', i, j, &
                         ' rel_err=', rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (DV vs D): ', max_err

    deallocate(a_orig, b_orig, ad_all, bd_all, a_dv, b_dv, ad_dv, bd_dv)
    deallocate(a_ref, b_ref, ad_ref, bd_ref)
  end subroutine
end program test_dgelst_dv
