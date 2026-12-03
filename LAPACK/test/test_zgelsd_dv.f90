! Test ZGELSD_DV: validate vector-forward tangents against central finite differences.
program test_zgelsd_dv
  implicit none
  call run_test(8, 5, 2, 3, 'Case 1: m>n (overdetermined)')
  write (*, '(1x,a)') 'All tests completed successfully.'
contains
  subroutine run_test(m, n, nrhs, ndir, label)
    integer, intent(in) :: m, n, nrhs, ndir
    character(*), intent(in) :: label

    external :: zgelsd, zgelsd_dv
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
    integer :: rank_dv, rank_fd
    integer :: iseed(4)
    integer :: iwork_fd(1000)
    double precision :: rval(1)
    complex*16 :: wq(1)
    complex*16, allocatable :: work(:)
    double precision :: rwork_fd(10000)

    complex*16, allocatable :: a_orig(:,:), b_orig(:,:)
    complex*16, allocatable :: ad_all(:,:,:), bd_all(:,:,:)
    complex*16, allocatable :: a_dv(:,:), b_dv(:,:)
    complex*16, allocatable :: ad_dv(:,:,:), bd_dv(:,:,:)
    double precision, allocatable :: s_dv(:), sd_dv(:,:), s_plus(:), s_minus(:)
    double precision :: rcond
    complex*16, allocatable :: a_plus(:,:), b_plus(:,:)
    complex*16, allocatable :: a_minus(:,:), b_minus(:,:)
    double precision :: max_err, rel_err, cd_abs

    mn = max(m, n)
    lda_v = m
    ldb_v = mn
    sol_dim = n

    allocate(a_orig(lda_v, n), b_orig(ldb_v, nrhs))
    allocate(ad_all(ndir, lda_v, n), bd_all(ndir, ldb_v, nrhs))
    allocate(a_dv(lda_v, n), b_dv(ldb_v, nrhs))
    allocate(ad_dv(ndir, lda_v, n), bd_dv(ndir, ldb_v, nrhs))
    allocate(s_dv(min(m,n)), sd_dv(ndir, min(m,n)), s_plus(min(m,n)), s_minus(min(m,n)))
    allocate(a_plus(lda_v, n), b_plus(ldb_v, nrhs))
    allocate(a_minus(lda_v, n), b_minus(ldb_v, nrhs))

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') label
    write (*, '(1x,a)') '========================================'

    iseed = (/3194, 1596, 1580, 3963/)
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
    rcond = -1.0d0

    ad_all = (0.0d0,0.0d0); bd_all = (0.0d0,0.0d0)
    do idir = 1, ndir
      do j = 1, n
        do i = 1, m
          call dlarnv(1, iseed, 1, rval)
          ad_all(idir, i, j) = rval(1) * 2.0d0 - (1.0d0,0.0d0)
        end do
      end do
      do j = 1, nrhs
        do i = 1, mn
          call dlarnv(1, iseed, 1, rval)
          bd_all(idir, i, j) = rval(1) * 2.0d0 - (1.0d0,0.0d0)
        end do
      end do
    end do

    a_dv = a_orig; b_dv = b_orig
    ad_dv = ad_all; bd_dv = bd_all
    sd_dv = 0.0d0
    call zgelsd_dv(m, n, nrhs, a_dv, ad_dv, lda_v, &
                  b_dv, bd_dv, ldb_v, s_dv, sd_dv, rcond, rank_dv, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: ZGELSD_DV returned info = ', info
      stop 1
    end if

    call zgelsd(m, n, nrhs, a_plus, lda_v, b_plus, &
                ldb_v, s_plus, rcond, rank_fd, wq, -1, rwork_fd, iwork_fd, info_fd)
    lwk = max(1, nint(dble(wq(1))))

    max_err = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, m
          a_plus(i, j) = a_orig(i, j) + hh * ad_all(idir, i, j)
        end do
      end do
      do j = 1, nrhs
        do i = 1, ldb_v
          b_plus(i, j) = b_orig(i, j) + hh * bd_all(idir, i, j)
        end do
      end do
      allocate(work(lwk))
      call zgelsd(m, n, nrhs, a_plus, lda_v, b_plus, &
                  ldb_v, s_plus, rcond, rank_fd, work, lwk, rwork_fd, iwork_fd, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZGELSD (+h) info = ', info_fd
        stop 0
      end if

      do j = 1, n
        do i = 1, m
          a_minus(i, j) = a_orig(i, j) - hh * ad_all(idir, i, j)
        end do
      end do
      do j = 1, nrhs
        do i = 1, ldb_v
          b_minus(i, j) = b_orig(i, j) - hh * bd_all(idir, i, j)
        end do
      end do
      allocate(work(lwk))
      call zgelsd(m, n, nrhs, a_minus, lda_v, b_minus, &
                  ldb_v, s_minus, rcond, rank_fd, work, lwk, rwork_fd, iwork_fd, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZGELSD (-h) info = ', info_fd
        stop 0
      end if

      do j = 1, nrhs
        do i = 1, sol_dim
          cd_abs = abs((b_plus(i, j) - b_minus(i, j)) / (2.0d0 * hh) - bd_dv(idir, i, j))
          if (abs(bd_dv(idir, i, j)) > 1.0d-10) then
            rel_err = cd_abs / abs(bd_dv(idir, i, j))
          else
            rel_err = cd_abs
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 1.0d-1) then
            write (*, *) 'FAIL: dir=', idir, ' (i,j)=', i, j, ' rel_err=', rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (FD): ', max_err

    deallocate(a_orig, b_orig, ad_all, bd_all, a_dv, b_dv, ad_dv, bd_dv, s_dv, sd_dv, s_plus, s_minus)
    deallocate(a_plus, a_minus, b_plus, b_minus)
  end subroutine
end program test_zgelsd_dv
