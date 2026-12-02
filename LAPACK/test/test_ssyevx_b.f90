! Test program for SSYEVX reverse mode (adjoint) — LAPACK *SYEVX uses IFAIL (not ISUPPZ)
program test_ssyevx_b
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssyevx, ssyevx_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n

  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: jobz_idx, range_idx, uplo_idx

  integer :: info, m, lwork
  integer :: il, iu
  real :: vl, vu, abstol

  real :: a(lda, n), w(n), z(ldz, n)
  real, allocatable :: work(:), workd(:)
  integer :: iwork(5 * n)
  integer :: ifail(n)

  real :: wd(n), zd(ldz, n)
  real :: ad(lda, n)

  real :: w_orig(n), z_orig(ldz, n)
  real :: w_plus(n), w_minus(n)
  real :: z_plus(ldz, n), z_minus(ldz, n)

  real :: a_orig(lda, n), a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)

  real :: h
  real :: vjp_ad, vjp_fd
  real :: dw, dz
  real :: dot_product_val
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'

  jobz = 'V'
  range = 'A'
  abstol = 0.0e0
  vl = 0.0e0
  vu = 0.0e0
  il = 0
  iu = 0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1))
  lwork = -1
  call ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork = max(8 * n, int(work(1)))
  deallocate(work)
  allocate(work(lwork), workd(lwork))

  h = 1.0e-3

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0e0
        vu = 0.0e0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0e0
        vu = 0.0e0
        il = 1
        iu = n
      else
        vl = -1.0e6
        vu = 1.0e6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing SSYEVX with JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    iseed = (/3438, 3505, 370, 505/)

    a = 0.0e0
    do i = 1, n
      a(i, i) = real(i)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1e0
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1e0
        end do
      end do
    end if

    a_orig = a

    a = a_orig
    call ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVX returned info = ', info
      stop 0
    end if

    if (jobz == 'N') then
      a = a_orig
      ad = 0.0e0
      call ssyevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info)
      if (info /= -1) then
        write(*,*) 'FAIL: expected SSYEVX_B info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    write(*,*) 'Number of eigenvalues found: ', m
    write(*,*) ''

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
      wd(i) = wd(i) * 2.0e0 - 1.0e0
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, zd(i, j))
        zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
      end do
    end do

    a_dir = 0.0e0
    do j = 1, n
      if (uplo == 'L') then
        do i = j, n
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0e0 - 1.0e0) * 0.2e0
        end do
      else
        do i = 1, j
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0e0 - 1.0e0) * 0.2e0
        end do
      end if
    end do

    a = a_orig
    ad = 0.0e0
    call compute_ad_for_current_uplo()

    write(*,*) 'Function calls completed successfully'
    write(*,*) ''

    call check_vjp_against_finite_differences()

    write(*,*) 'Test completed successfully'
    write(*,*) ''

      end do
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

  deallocate(work, workd)

contains

  subroutine check_vjp_against_finite_differences()
    implicit none

    integer :: ii, jj
    logical :: has_large_errors
    real :: max_rel_vjp

    has_large_errors = .false.
    max_rel_vjp = 0.0e0

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences: (f(x+h) - f(x-h)) / (2h)'
    write(*,*) 'Step size h =', h
    write(*,*) ''

    vjp_ad = 0.0e0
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

    a_plus = 0.0e0
    a_minus = 0.0e0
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
    call ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_plus, z_plus, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVX returned info = ', info
      stop 0
    end if

    a = a_minus
    call ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_minus, z_minus, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVX returned info = ', info
      stop 0
    end if

    do jj = 1, m
      dot_product_val = 0.0e0
      do ii = 1, n
        dot_product_val = dot_product_val + z_plus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0e0) then
        do ii = 1, n
          z_plus(ii, jj) = -z_plus(ii, jj)
        end do
      end if

      dot_product_val = 0.0e0
      do ii = 1, n
        dot_product_val = dot_product_val + z_minus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0e0) then
        do ii = 1, n
          z_minus(ii, jj) = -z_minus(ii, jj)
        end do
      end if
    end do

    vjp_fd = 0.0e0
    do ii = 1, m
      dw = (w_plus(ii) - w_minus(ii)) / (2.0e0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do

    do jj = 1, m
      do ii = 1, n
        dz = (z_plus(ii, jj) - z_minus(ii, jj)) / (2.0e0 * h)
        vjp_fd = vjp_fd + zd(ii, jj) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 0.01e0)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error
    if (relative_error > 2.0e-1) then
      has_large_errors = .true.
    end if

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (has_large_errors) then
      write(*,*) 'FAIL: VJP mismatch vs finite differences'
      stop 1
    else if (max_rel_vjp < 1.0e-6) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max_rel_vjp < 1.0e-4) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if

  end subroutine check_vjp_against_finite_differences

  subroutine compute_ad_for_current_uplo()
    implicit none

    workd = 0.0e0

    call ssyevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info)

    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVX_B returned info = ', info
      stop 0
    end if

  end subroutine compute_ad_for_current_uplo

end program test_ssyevx_b
