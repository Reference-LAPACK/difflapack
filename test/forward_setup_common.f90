! Shared defaults for forward scalar / forward vector test drivers.
! Matched-name pairs (test_<r>.f90 and test_<r>_vector.f90) should use the same
! RNG seed and the same matrix construction order so routine-by-routine parity
! checks are meaningful.
!
! ---------------------------------------------------------------------------
! Parity semantics (forward vector vs forward scalar)
! ---------------------------------------------------------------------------
! - A vector driver uses NDIR tangent directions. It must apply the *same*
!   validation recipe (finite-difference step, reordering, guards, tolerances,
!   SKIP:/PASS:/FAIL: messages) as the scalar driver.
! - Vector PASS: every direction must satisfy the checks that the scalar run
!   applies to its single direction. (Equivalently: failing any direction
!   fails the vector test with the same outcome class as the scalar would use.)
! - Migrating drivers: call test_forward_rng_init_default() once at startup
!   (after "implicit none" / declarations), matching scalar. For direction 1,
!   consume the same random draws in the same order as the scalar program when
!   building A' (or packed perturbations); add further draws only for extra
!   directions.
! ---------------------------------------------------------------------------
module test_forward_setup_common
  implicit none
  private
  public :: test_forward_seed_value, test_forward_seed_fill, test_forward_rng_init_default

  integer, parameter :: test_forward_seed_value = 42

contains

  pure subroutine test_forward_seed_fill(seed_array)
    integer, intent(out) :: seed_array(:)
    seed_array = test_forward_seed_value
  end subroutine test_forward_seed_fill

  subroutine test_forward_rng_init_default(seed_array)
    integer, intent(inout) :: seed_array(:)
    call test_forward_seed_fill(seed_array)
    call random_seed(put=seed_array)
  end subroutine test_forward_rng_init_default

end module test_forward_setup_common
