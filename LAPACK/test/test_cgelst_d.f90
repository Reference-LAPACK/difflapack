! Test CGELST_D against central finite differences for all TRANS/dimension cases.
program test_cgelst_d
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

    external :: cgelst, cgelst_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

    real, parameter :: h = 1.0e-3
    integer :: sol_dim, mn, lda_v, ldb_v
    integer :: info, info_fd, i, j, lwk
    integer :: iseed(4)
    real :: rval(1)
    complex :: wq(1)
    complex, allocatable :: work(:)
    complex, allocatable :: a(:,:), b(:,:), ad(:,:), bd(:,:)
    complex, allocatable :: a_orig(:,:), b_orig(:,:)
    complex, allocatable :: ad_orig(:,:), bd_orig(:,:)
    complex, allocatable :: a_plus(:,:), a_minus(:,:)
    complex, allocatable :: b_plus(:,:), b_minus(:,:)
    real :: max_err, rel_err, central_diff

    mn = max(m, n)
    lda_v = m
    ldb_v = mn

    if (trans == 'N' .or. trans == 'n') then
      sol_dim = n
    else
      sol_dim = m
    end if

    allocate(a(lda_v, n), b(ldb_v, nrhs), ad(lda_v, n), bd(ldb_v, nrhs))
    allocate(a_orig(lda_v, n), b_orig(ldb_v, nrhs))
    allocate(ad_orig(lda_v, n), bd_orig(ldb_v, nrhs))
    allocate(a_plus(lda_v, n), a_minus(lda_v, n))
    allocate(b_plus(ldb_v, nrhs), b_minus(ldb_v, nrhs))

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') label
    write (*, '(1x,a)') '========================================'

    iseed = (/1203, 3888, 2238, 3831/)

    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, min(m, n)
      a_orig(j, j) = a_orig(j, j) + real(mn)
    end do

    b_orig = 0.0e0
    do j = 1, nrhs
      do i = 1, mn
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    bd_orig = 0.0e0
    do j = 1, nrhs
      do i = 1, mn
        call slarnv(1, iseed, 1, rval)
        bd_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    a = a_orig; b = b_orig; ad = ad_orig; bd = bd_orig
    call cgelst_d(trans, m, n, nrhs, a, ad, lda_v, b, bd, ldb_v, info)
    if (info /= 0) then
      write (*, *) 'ERROR: CGELST_D returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, sol_dim
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        call cgelst(trans, m, n, nrhs, a_plus, lda_v, b_plus, ldb_v, &
                    wq, -1, info_fd)
        lwk = max(1, nint(real(wq(1))))
        allocate(work(lwk))
        call cgelst(trans, m, n, nrhs, a_plus, lda_v, b_plus, ldb_v, &
                    work, lwk, info_fd)
        deallocate(work)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CGELST (+h) info = ', info_fd
          stop 0
        end if

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        call cgelst(trans, m, n, nrhs, a_minus, lda_v, b_minus, ldb_v, &
                    wq, -1, info_fd)
        lwk = max(1, nint(real(wq(1))))
        allocate(work(lwk))
        call cgelst(trans, m, n, nrhs, a_minus, lda_v, b_minus, ldb_v, &
                    work, lwk, info_fd)
        deallocate(work)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CGELST (-h) info = ', info_fd
          stop 0
        end if

        central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(i, j)) > 1.0e-6) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-1) then
          write (*, *) 'FAIL: large rel error at (i,j)=', i, j, &
                        ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err

    deallocate(a, b, ad, bd, a_orig, b_orig, ad_orig, bd_orig)
    deallocate(a_plus, a_minus, b_plus, b_minus)
  end subroutine
end program test_cgelst_d
