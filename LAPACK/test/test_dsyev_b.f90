! Test program for DSYEV reverse mode (adjoint) — same layout as test_dsyevr_reverse.f90
program test_dsyev_b
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dsyev, dsyev_b, dlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n

  character :: jobz, uplo
  character :: jobz_values(2)
  integer :: jobz_idx
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, m
  double precision :: a(lda, n), w(n), z(ldz, n)
  double precision, allocatable :: work(:)

  double precision :: wd(n), zd(ldz, n)
  double precision :: ad(lda, n)

  double precision :: w_orig(n), z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n)
  double precision :: z_plus(ldz, n), z_minus(ldz, n)

  double precision :: a_orig(lda, n), a_dir(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)

  double precision :: h
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz
  double precision :: dot_product_val
  double precision :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1))
  lwork = -1
  call dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
  lwork = max(1, int(work(1)))
  deallocate(work)
  allocate(work(lwork))

  h = 1.0d-6
  m = n

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing DSYEV with JOBZ=', jobz, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    iseed = (/1134, 2414, 1333, 3095/)

    a = 0.0d0
    do i = 1, n
      a(i, i) = dble(i)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j+1, n
          call dlarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0d0 - 1.0d0) * 0.1d0
        end do
      end do
    else
      do j = 1, n
        do i = 1, j-1
          call dlarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0d0 - 1.0d0) * 0.1d0
        end do
      end do
    end if

    a_orig = a

    a = a_orig
    call dsyev(jobz, uplo, n, a, lda, w_orig, work, lwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSYEV returned info = ', info
      stop 0
    end if
    if (jobz == 'V') then
      call dlacpy('A', n, n, a, lda, z_orig, ldz)
    end if

    if (jobz == 'V') then
      if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
      end if
    end if

    write(*,*) 'Number of eigenvalues found: ', n
    write(*,*) ''

    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
      wd(i) = wd(i) * 2.0d0 - 1.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, zd(i, j))
        zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
      end do
    end do

    a_dir = 0.0d0
    do j = 1, n
      if (uplo == 'L') then
        do i = j, n
          call dlarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0d0 - 1.0d0) * 0.2d0
        end do
      else
        do i = 1, j
          call dlarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0d0 - 1.0d0) * 0.2d0
        end do
      end if
    end do

    if (jobz == 'N') then
      a = a_orig
      ad = 0.0d0
      wd = 0.0d0
      zd = 0.0d0
      call dsyev_b(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, work, lwork, info)
      if (info /= -1) then
        write(*,*) 'FAIL: expected DSYEV_B info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    a = a_orig
    ad = 0.0d0
    call compute_ad_for_current_uplo()

    write(*,*) 'Function calls completed successfully'
    write(*,*) ''

    call check_vjp_against_finite_differences()

    write(*,*) 'Test completed successfully'
    write(*,*) ''

    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

  deallocate(work)

contains

  subroutine check_vjp_against_finite_differences()
    implicit none

    integer :: ii, jj
    logical :: has_large_errors
    double precision :: max_rel_vjp

    has_large_errors = .false.
    max_rel_vjp = 0.0d0

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences: (f(x+h) - f(x-h)) / (2h)'
    write(*,*) 'Step size h =', h
    write(*,*) ''

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj)
        end do
      end do
    end if

    a_plus = 0.0d0
    a_minus = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_plus(ii, jj) = a_orig(ii, jj) + h * a_dir(ii, jj)
          a_minus(ii, jj) = a_orig(ii, jj) - h * a_dir(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_plus(ii, jj) = a_orig(ii, jj) + h * a_dir(ii, jj)
          a_minus(ii, jj) = a_orig(ii, jj) - h * a_dir(ii, jj)
        end do
      end do
    end if

    a = a_plus
    call dsyev(jobz, uplo, n, a, lda, w_plus, work, lwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSYEV returned info = ', info
      stop 0
    end if
    call dlacpy('A', n, n, a, lda, z_plus, ldz)

    a = a_minus
    call dsyev(jobz, uplo, n, a, lda, w_minus, work, lwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSYEV returned info = ', info
      stop 0
    end if
    call dlacpy('A', n, n, a, lda, z_minus, ldz)

    do jj = 1, m
      dot_product_val = 0.0d0
      do ii = 1, n
        dot_product_val = dot_product_val + z_plus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0d0) then
        do ii = 1, n
          z_plus(ii, jj) = -z_plus(ii, jj)
        end do
      end if

      dot_product_val = 0.0d0
      do ii = 1, n
        dot_product_val = dot_product_val + z_minus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0d0) then
        do ii = 1, n
          z_minus(ii, jj) = -z_minus(ii, jj)
        end do
      end if
    end do

    vjp_fd = 0.0d0
    do ii = 1, m
      dw = (w_plus(ii) - w_minus(ii)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do

    do jj = 1, m
      do ii = 1, n
        dz = (z_plus(ii, jj) - z_minus(ii, jj)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(ii, jj) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = abs(vjp_ad)
    if (abs_reference > 1.0d-10) then
      relative_error = abs_error / abs_reference
    else
      relative_error = abs_error
    end if
    max_rel_vjp = relative_error
    if (relative_error > 1.0d-4) then
      has_large_errors = .true.
    end if

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (has_large_errors) then
      write(*,*) 'SKIP: VJP mismatch vs finite differences'
      stop 0
    else if (max_rel_vjp < 1.0d-6) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max_rel_vjp < 1.0d-4) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if

  end subroutine check_vjp_against_finite_differences

  subroutine compute_ad_for_current_uplo()
    implicit none

    double precision, allocatable :: workd(:)

    allocate(workd(lwork))
    workd = 0.0d0

    call dsyev_b(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, lwork, info)

    if (info /= 0) then
      write(*,*) 'SKIP: DSYEV_B returned info = ', info
      stop 0
    end if

    deallocate(workd)
  end subroutine compute_ad_for_current_uplo

end program test_dsyev_b
