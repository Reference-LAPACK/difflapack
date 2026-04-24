! Shared helpers for test_*_ggev*_reverse.f90 — reordering and matrix/tangent setup
! aligned with scalar/vector forward GGEV tests (same fills via this module).
! Diagonal B uses 2 + 0.25*(i-1) (scaled identity-like) for a well-conditioned pencil.
! Design notes (FD step h, scalar functional, tolerances): docs/README_GGEV_REVERSE.md
! Named ggev_reverse_test_common.f90 so the Makefile test_%.o pattern does not pick it up.
module test_ggev_reverse_common
  implicit none
  private
  public :: reorder_ggev_real_dp, reorder_ggev_real_sp
  public :: reorder_ggev_complex_sp, reorder_ggev_complex_dp
  public :: ggev_reverse_fill_real_dp, ggev_reverse_fill_real_sp
  public :: ggev_reverse_fill_complex_sp, ggev_reverse_fill_complex_dp
  public :: ggev_reverse_fill_real_dp_ddirs, ggev_reverse_fill_complex_dp_ddirs
  public :: ggev_reverse_fill_real_sp_ddirs, ggev_reverse_fill_complex_sp_ddirs
  public :: ggev_precheck_tiny_eigengap_complex_dp, ggev_precheck_tiny_eigengap_complex_sp

contains

subroutine reorder_ggev_real_dp(n_in, alphar_ref, alphai_ref, beta_ref, &
    alphar_target, alphai_target, beta_target)
  integer, intent(in) :: n_in
  double precision, intent(in) :: alphar_ref(n_in), alphai_ref(n_in), beta_ref(n_in)
  double precision, intent(inout) :: alphar_target(n_in), alphai_target(n_in), beta_target(n_in)
  integer :: i, j, best_j, perm(n_in)
  logical :: used(n_in)
  double precision :: best_diff, diff, alphar_temp(n_in), alphai_temp(n_in), beta_temp(n_in)
  double precision :: lambda_ref, lambda_target

  used = .false.
  do i = 1, n_in
    best_diff = 1.0d30
    best_j = i
    if (abs(beta_ref(i)) > 1.0d-10) then
      if (abs(alphai_ref(i)) < 1.0d-8) then
        lambda_ref = alphar_ref(i) / beta_ref(i)
        do j = 1, n_in
          if (.not. used(j) .and. abs(beta_target(j)) > 1.0d-10 .and. abs(alphai_target(j)) < 1.0d-8) then
            lambda_target = alphar_target(j) / beta_target(j)
            diff = abs(lambda_ref - lambda_target)
            if (diff < best_diff) then
              best_diff = diff
              best_j = j
            end if
          end if
        end do
      else
        do j = 1, n_in
          if (.not. used(j) .and. abs(beta_target(j)) > 1.0d-10 .and. abs(alphai_target(j)) > 1.0d-8) then
            diff = sqrt((alphar_ref(i)/beta_ref(i) - alphar_target(j)/beta_target(j))**2 + &
                (alphai_ref(i)/beta_ref(i) - alphai_target(j)/beta_target(j))**2)
            if (diff < best_diff) then
              best_diff = diff
              best_j = j
            end if
          end if
        end do
      end if
    end if
    perm(i) = best_j
    used(best_j) = .true.
  end do
  do i = 1, n_in
    alphar_temp(i) = alphar_target(perm(i))
    alphai_temp(i) = alphai_target(perm(i))
    beta_temp(i) = beta_target(perm(i))
  end do
  alphar_target = alphar_temp
  alphai_target = alphai_temp
  beta_target = beta_temp
end subroutine reorder_ggev_real_dp

subroutine reorder_ggev_real_sp(n_in, alphar_ref, alphai_ref, beta_ref, &
    alphar_target, alphai_target, beta_target)
  integer, intent(in) :: n_in
  real, intent(in) :: alphar_ref(n_in), alphai_ref(n_in), beta_ref(n_in)
  real, intent(inout) :: alphar_target(n_in), alphai_target(n_in), beta_target(n_in)
  integer :: i, j, best_j, perm(n_in)
  logical :: used(n_in)
  real :: best_diff, diff, alphar_temp(n_in), alphai_temp(n_in), beta_temp(n_in)
  real :: lambda_ref, lambda_target

  used = .false.
  do i = 1, n_in
    best_diff = 1.0e30
    best_j = i
    if (abs(beta_ref(i)) > 1.0e-10) then
      if (abs(alphai_ref(i)) < 1.0e-8) then
        lambda_ref = alphar_ref(i) / beta_ref(i)
        do j = 1, n_in
          if (.not. used(j) .and. abs(beta_target(j)) > 1.0e-10 .and. abs(alphai_target(j)) < 1.0e-8) then
            lambda_target = alphar_target(j) / beta_target(j)
            diff = abs(lambda_ref - lambda_target)
            if (diff < best_diff) then
              best_diff = diff
              best_j = j
            end if
          end if
        end do
      else
        do j = 1, n_in
          if (.not. used(j) .and. abs(beta_target(j)) > 1.0e-10 .and. abs(alphai_target(j)) > 1.0e-8) then
            diff = sqrt((alphar_ref(i)/beta_ref(i) - alphar_target(j)/beta_target(j))**2 + &
                (alphai_ref(i)/beta_ref(i) - alphai_target(j)/beta_target(j))**2)
            if (diff < best_diff) then
              best_diff = diff
              best_j = j
            end if
          end if
        end do
      end if
    end if
    perm(i) = best_j
    used(best_j) = .true.
  end do
  do i = 1, n_in
    alphar_temp(i) = alphar_target(perm(i))
    alphai_temp(i) = alphai_target(perm(i))
    beta_temp(i) = beta_target(perm(i))
  end do
  alphar_target = alphar_temp
  alphai_target = alphai_temp
  beta_target = beta_temp
end subroutine reorder_ggev_real_sp

subroutine reorder_ggev_complex_sp(n_in, alpha_ref, beta_ref, alpha_target, beta_target)
  integer, intent(in) :: n_in
  complex, intent(in) :: alpha_ref(n_in), beta_ref(n_in)
  complex, intent(inout) :: alpha_target(n_in), beta_target(n_in)
  integer :: i, j, best_j, perm(n_in)
  logical :: used(n_in)
  real :: best_diff, diff
  complex :: alpha_temp(n_in), beta_temp(n_in)
  complex :: lambda_ref, lambda_target

  used = .false.
  do i = 1, n_in
    best_diff = 1.0e30
    best_j = i
    if (abs(beta_ref(i)) > 1.0e-10) then
      lambda_ref = alpha_ref(i) / beta_ref(i)
      do j = 1, n_in
        if (.not. used(j) .and. abs(beta_target(j)) > 1.0e-10) then
          lambda_target = alpha_target(j) / beta_target(j)
          diff = abs(lambda_ref - lambda_target)
          if (diff < best_diff) then
            best_diff = diff
            best_j = j
          end if
        end if
      end do
    end if
    perm(i) = best_j
    used(best_j) = .true.
  end do
  do i = 1, n_in
    alpha_temp(i) = alpha_target(perm(i))
    beta_temp(i) = beta_target(perm(i))
  end do
  alpha_target = alpha_temp
  beta_target = beta_temp
end subroutine reorder_ggev_complex_sp

subroutine reorder_ggev_complex_dp(n_in, alpha_ref, beta_ref, alpha_target, beta_target)
  integer, intent(in) :: n_in
  complex*16, intent(in) :: alpha_ref(n_in), beta_ref(n_in)
  complex*16, intent(inout) :: alpha_target(n_in), beta_target(n_in)
  integer :: i, j, best_j, perm(n_in)
  logical :: used(n_in)
  double precision :: best_diff, diff
  complex*16 :: alpha_temp(n_in), beta_temp(n_in)
  complex*16 :: lambda_ref, lambda_target

  used = .false.
  do i = 1, n_in
    best_diff = 1.0d30
    best_j = i
    if (abs(beta_ref(i)) > 1.0d-10) then
      lambda_ref = alpha_ref(i) / beta_ref(i)
      do j = 1, n_in
        if (.not. used(j) .and. abs(beta_target(j)) > 1.0d-10) then
          lambda_target = alpha_target(j) / beta_target(j)
          diff = abs(lambda_ref - lambda_target)
          if (diff < best_diff) then
            best_diff = diff
            best_j = j
          end if
        end if
      end do
    end if
    perm(i) = best_j
    used(best_j) = .true.
  end do
  do i = 1, n_in
    alpha_temp(i) = alpha_target(perm(i))
    beta_temp(i) = beta_target(perm(i))
  end do
  alpha_target = alpha_temp
  beta_target = beta_temp
end subroutine reorder_ggev_complex_dp

subroutine ggev_reverse_fill_real_dp(n, lda, ldb, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb
  double precision, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n), bd(ldb, n)
  integer :: i, j
  double precision :: rval
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = 1.0d0 + (i - 1) * 0.5d0
        b(i, j) = 2.0d0 + 0.25d0 * dble(i - 1)
      else
        a(i, j) = 0.1d0 * (i + j) / (2.0d0 * n)
        b(i, j) = 0.05d0 * (i + j) / (2.0d0 * n)
      end if
      call random_number(rval)
      ad(i, j) = (rval * 2 - 1) * 0.001d0
      call random_number(rval)
      bd(i, j) = (rval * 2 - 1) * 0.001d0
    end do
  end do
end subroutine ggev_reverse_fill_real_dp

subroutine ggev_reverse_fill_real_sp(n, lda, ldb, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb
  real, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n), bd(ldb, n)
  integer :: i, j
  real :: rval
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = 1.0e0 + (i - 1) * 0.5e0
        b(i, j) = 2.0e0 + 0.25e0 * real(i - 1)
      else
        a(i, j) = 0.1e0 * (i + j) / (2.0e0 * n)
        b(i, j) = 0.05e0 * (i + j) / (2.0e0 * n)
      end if
      call random_number(rval)
      ad(i, j) = (rval * 2 - 1) * 0.001e0
      call random_number(rval)
      bd(i, j) = (rval * 2 - 1) * 0.001e0
    end do
  end do
end subroutine ggev_reverse_fill_real_sp

subroutine ggev_reverse_fill_complex_sp(n, lda, ldb, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb
  complex, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n), bd(ldb, n)
  integer :: i, j
  real :: rval1, rval2
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = cmplx(1.0e0 + (i - 1) * 0.5e0, 0.0e0)
        b(i, j) = cmplx(2.0e0 + 0.25e0 * real(i - 1), 0.0e0)
      else
        a(i, j) = cmplx(0.1e0 * (i + j) / (2.0e0 * n), 0.0e0)
        b(i, j) = cmplx(0.05e0 * (i + j) / (2.0e0 * n), 0.0e0)
      end if
      call random_number(rval1)
      call random_number(rval2)
      ad(i, j) = cmplx((rval1 * 2 - 1) * 0.001e0, (rval2 * 2 - 1) * 0.001e0)
      call random_number(rval1)
      call random_number(rval2)
      bd(i, j) = cmplx((rval1 * 2 - 1) * 0.001e0, (rval2 * 2 - 1) * 0.001e0)
    end do
  end do
end subroutine ggev_reverse_fill_complex_sp

subroutine ggev_reverse_fill_complex_dp(n, lda, ldb, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb
  complex*16, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n), bd(ldb, n)
  integer :: i, j
  double precision :: rval1, rval2
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = dcmplx(1.0d0 + (i - 1) * 0.5d0, 0.0d0)
        b(i, j) = dcmplx(2.0d0 + 0.25d0 * dble(i - 1), 0.0d0)
      else
        a(i, j) = dcmplx(0.1d0 * (i + j) / (2.0d0 * n), 0.0d0)
        b(i, j) = dcmplx(0.05d0 * (i + j) / (2.0d0 * n), 0.0d0)
      end if
      call random_number(rval1)
      call random_number(rval2)
      ad(i, j) = dcmplx((rval1 * 2 - 1) * 0.001d0, (rval2 * 2 - 1) * 0.001d0)
      call random_number(rval1)
      call random_number(rval2)
      bd(i, j) = dcmplx((rval1 * 2 - 1) * 0.001d0, (rval2 * 2 - 1) * 0.001d0)
    end do
  end do
end subroutine ggev_reverse_fill_complex_dp

subroutine ggev_reverse_fill_real_dp_ddirs(n, lda, ldb, nd_in, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb, nd_in
  double precision, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n, nd_in), bd(ldb, n, nd_in)
  integer :: i, j, k
  double precision :: rval
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = 1.0d0 + (i - 1) * 0.5d0
        b(i, j) = 2.0d0 + 0.25d0 * dble(i - 1)
      else
        a(i, j) = 0.1d0 * (i + j) / (2.0d0 * n)
        b(i, j) = 0.05d0 * (i + j) / (2.0d0 * n)
      end if
    end do
  end do
  do k = 1, nd_in
    do j = 1, n
      do i = 1, n
        call random_number(rval)
        ad(i, j, k) = (rval * 2 - 1) * 0.001d0
        call random_number(rval)
        bd(i, j, k) = (rval * 2 - 1) * 0.001d0
      end do
    end do
  end do
end subroutine ggev_reverse_fill_real_dp_ddirs

subroutine ggev_reverse_fill_real_sp_ddirs(n, lda, ldb, nd_in, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb, nd_in
  real, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n, nd_in), bd(ldb, n, nd_in)
  integer :: i, j, k
  real :: rval
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = 1.0e0 + (i - 1) * 0.5e0
        b(i, j) = 2.0e0 + 0.25e0 * real(i - 1)
      else
        a(i, j) = 0.1e0 * (i + j) / (2.0e0 * n)
        b(i, j) = 0.05e0 * (i + j) / (2.0e0 * n)
      end if
    end do
  end do
  do k = 1, nd_in
    do j = 1, n
      do i = 1, n
        call random_number(rval)
        ad(i, j, k) = (rval * 2 - 1) * 0.001e0
        call random_number(rval)
        bd(i, j, k) = (rval * 2 - 1) * 0.001e0
      end do
    end do
  end do
end subroutine ggev_reverse_fill_real_sp_ddirs

subroutine ggev_reverse_fill_complex_dp_ddirs(n, lda, ldb, nd_in, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb, nd_in
  complex*16, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n, nd_in), bd(ldb, n, nd_in)
  integer :: i, j, k
  double precision :: rval1, rval2
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = dcmplx(1.0d0 + (i - 1) * 0.5d0, 0.0d0)
        b(i, j) = dcmplx(2.0d0 + 0.25d0 * dble(i - 1), 0.0d0)
      else
        a(i, j) = dcmplx(0.1d0 * (i + j) / (2.0d0 * n), 0.0d0)
        b(i, j) = dcmplx(0.05d0 * (i + j) / (2.0d0 * n), 0.0d0)
      end if
    end do
  end do
  do k = 1, nd_in
    do j = 1, n
      do i = 1, n
        call random_number(rval1)
        call random_number(rval2)
        ad(i, j, k) = dcmplx((rval1 * 2 - 1) * 0.001d0, (rval2 * 2 - 1) * 0.001d0)
        call random_number(rval1)
        call random_number(rval2)
        bd(i, j, k) = dcmplx((rval1 * 2 - 1) * 0.001d0, (rval2 * 2 - 1) * 0.001d0)
      end do
    end do
  end do
end subroutine ggev_reverse_fill_complex_dp_ddirs

subroutine ggev_reverse_fill_complex_sp_ddirs(n, lda, ldb, nd_in, a, b, ad, bd)
  integer, intent(in) :: n, lda, ldb, nd_in
  complex, intent(out) :: a(lda, n), b(ldb, n), ad(lda, n, nd_in), bd(ldb, n, nd_in)
  integer :: i, j, k
  real :: rval1, rval2
  do j = 1, n
    do i = 1, n
      if (i == j) then
        a(i, j) = cmplx(1.0e0 + (i - 1) * 0.5e0, 0.0e0)
        b(i, j) = cmplx(2.0e0 + 0.25e0 * real(i - 1), 0.0e0)
      else
        a(i, j) = cmplx(0.1e0 * (i + j) / (2.0e0 * n), 0.0e0)
        b(i, j) = cmplx(0.05e0 * (i + j) / (2.0e0 * n), 0.0e0)
      end if
    end do
  end do
  do k = 1, nd_in
    do j = 1, n
      do i = 1, n
        call random_number(rval1)
        call random_number(rval2)
        ad(i, j, k) = cmplx((rval1 * 2 - 1) * 0.001e0, (rval2 * 2 - 1) * 0.001e0)
        call random_number(rval1)
        call random_number(rval2)
        bd(i, j, k) = cmplx((rval1 * 2 - 1) * 0.001e0, (rval2 * 2 - 1) * 0.001e0)
      end do
    end do
  end do
end subroutine ggev_reverse_fill_complex_sp_ddirs

! gfortran module files do not reliably export complex-scalar-eigengap *functions* from
! test_precheck_common; expose the same guard as subroutines here (see scalar *_reverse.f90).
subroutine ggev_precheck_tiny_eigengap_complex_dp(lvals, nvals, is_ill_conditioned)
  integer, intent(in) :: nvals
  complex*16, intent(in) :: lvals(nvals)
  logical, intent(out) :: is_ill_conditioned
  integer :: i, j
  double precision :: min_gap, scale

  if (nvals <= 1) then
    is_ill_conditioned = .false.
    return
  end if

  scale = 1.0d0
  do i = 1, nvals
    scale = max(scale, abs(lvals(i)))
  end do

  min_gap = huge(1.0d0)
  do i = 1, nvals - 1
    do j = i + 1, nvals
      min_gap = min(min_gap, abs(lvals(i) - lvals(j)))
    end do
  end do

  is_ill_conditioned = (min_gap < 1.0d-10 * scale)
end subroutine ggev_precheck_tiny_eigengap_complex_dp

subroutine ggev_precheck_tiny_eigengap_complex_sp(lvals, nvals, is_ill_conditioned)
  integer, intent(in) :: nvals
  complex, intent(in) :: lvals(nvals)
  logical, intent(out) :: is_ill_conditioned
  integer :: i, j
  real :: min_gap, scale

  if (nvals <= 1) then
    is_ill_conditioned = .false.
    return
  end if

  scale = 1.0
  do i = 1, nvals
    scale = max(scale, abs(lvals(i)))
  end do

  min_gap = huge(1.0)
  do i = 1, nvals - 1
    do j = i + 1, nvals
      min_gap = min(min_gap, abs(lvals(i) - lvals(j)))
    end do
  end do

  is_ill_conditioned = (min_gap < 1.0e-10 * scale)
end subroutine ggev_precheck_tiny_eigengap_complex_sp

end module test_ggev_reverse_common
