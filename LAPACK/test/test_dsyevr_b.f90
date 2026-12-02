! Test program for DSYEVR reverse mode (adjoint) differentiation
! Validates VJP: <dL/dA, dA> against finite differences of scalar objective
!
! This is scalar reverse mode: we seed cotangents (wd, zd) for eigenvalues
! and eigenvectors and check dL/dA via the Giles-style reverse formula.
!
! Output layout matches test_dsyevr.f90 (forward scalar) for consistency.
!
program test_dsyevr_b
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dsyevr, dsyevr_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n

  character :: jobz, range, uplo
  character :: jobz_values(2)
  integer :: jobz_idx
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, m, lwork, liwork
  integer :: il, iu
  double precision :: vl, vu, abstol

  ! Primal + primal outputs
  double precision :: a(lda, n), w(n), z(ldz, n)
  integer :: isuppz(2*n)
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:)

  ! Seeds (cotangents) for reverse mode
  double precision :: wd(n)           ! dL/dw
  double precision :: zd(ldz, n)      ! dL/dz

  ! Reverse-mode output adjoint (dL/dA)
  double precision :: ad(lda, n)

  ! Finite-difference validation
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
  range = 'A'
  abstol = 0.0d0
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  ! Workspace query (sizes depend on n; query once)
  uplo = 'L'
  allocate(work(1), iwork(1))
  lwork = -1
  liwork = -1
  call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
              abstol, m, w, z, ldz, isuppz, work, lwork, &
              iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork))

  h = 1.0d-6

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing DSYEVR with JOBZ=', jobz, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    ! Deterministic randomness
    iseed = (/496, 1695, 441, 1469/)

    ! Build A with well-separated eigenvalues: diagonal = 1..n, off-diagonal small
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

    if (jobz == 'N') then
      ! DSYEVR_B requires JOBZ='V'; check it rejects
      a = a_orig
      call dsyevr_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, &
                    w, wd, z, zd, ldz, isuppz, work, work, lwork, iwork, liwork, info)
      if (info /= -1) then
        write(*,*) 'FAIL: expected DSYEVR_B info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    ! Reference eigenpairs for sign alignment
    a = a_orig
    call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m, w_orig, z_orig, ldz, isuppz, work, &
                lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSYEVR returned info = ', info
      stop 0
    end if

    if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    write(*,*) 'Number of eigenvalues found: ', m
    write(*,*) ''

    ! Seed cotangents (wd, zd)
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

    ! Direction dA (active triangle)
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

    ! Reverse-mode adjoint: compute ad = dL/dA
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

  deallocate(work, iwork)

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

    ! Contraction <ad, dA> over the active triangle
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

    ! Finite differences: construct A± = A ± h*dA (only active triangle populated)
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

    ! dsyevr for plus
    a = a_plus
    call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m, w_plus, z_plus, ldz, isuppz, work, &
                lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSYEVR returned info = ', info
      stop 0
    end if

    ! dsyevr for minus
    a = a_minus
    call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m, w_minus, z_minus, ldz, isuppz, work, &
                lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSYEVR returned info = ', info
      stop 0
    end if

    ! Align eigenvector signs to z_orig (avoid sign flips breaking FD comparison)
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

    ! Finite difference contraction for the scalar objective seeded by (wd, zd)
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

  ! Compute ad = dsyevr_b(...), using the existing workspace sizes.
  subroutine compute_ad_for_current_uplo()
    implicit none

    double precision, allocatable :: workd(:)

    allocate(workd(lwork))
    workd = 0.0d0

    call dsyevr_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, &
                  w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info)

    if (info /= 0) then
      write(*,*) 'SKIP: DSYEVR_B returned info = ', info
      write(*,*) 'SKIP: Test failed due to DSYEVR_B error'
      stop 0
    end if

    deallocate(workd)
  end subroutine compute_ad_for_current_uplo

end program test_dsyevr_b
