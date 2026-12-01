!  SSTERF_D: Forward-mode differentiated SSTERF (eigenvalues only)
!
!  SSTERF computes all eigenvalues of a symmetric tridiagonal matrix.
!  This derivative routine internally computes eigenvectors (using SSTEQR)
!  to apply the Giles formula for eigenvalue derivatives.
!
!  =====================================================================
!  OPTIMIZATION: Uses SGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE SSTERF_DV(n, d, dd, e, ed, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  INTEGER, INTENT(IN) :: n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(INOUT) :: dd(ndir, n)
  REAL, INTENT(IN) :: ed(ndir, n-1)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, info_internal

!     .. Local Arrays ..
  REAL, ALLOCATABLE :: d_copy(:), e_copy(:), z(:,:), work(:)
  REAL, ALLOCATABLE :: AB(:,:), Temp(:,:), VtTdV(:,:)

!     .. External Subroutines ..
  EXTERNAL :: SSTEQR, SGEMM, SGBMV

!     .. Executable Statements ..

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  block
    REAL :: d0(n)
    REAL :: e0(max(1, n - 1))
    REAL :: dd_tmp(n)
    REAL :: ed_tmp(max(1, n - 1))
    d0(1:n) = d(1:n)
    IF (n > 1) e0(1:n-1) = e(1:n-1)
    DO idir = 1, ndir
      d(1:n) = d0
      IF (n > 1) e(1:n-1) = e0
      dd_tmp(1:n) = dd(idir, 1:n)
      IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
      CALL SSTERF_D(n, d, dd_tmp, e, ed_tmp, info)
      dd(idir, 1:n) = dd_tmp(1:n)
      IF (INFO /= 0) RETURN
    END DO
  end block

END SUBROUTINE SSTERF_DV
