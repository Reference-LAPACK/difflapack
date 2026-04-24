!  DSTERF_D: Forward-mode differentiated DSTERF (eigenvalues only)
!
!  DSTERF computes all eigenvalues of a symmetric tridiagonal matrix.
!  This derivative routine internally computes eigenvectors (using DSTEQR)
!  to apply the Giles formula for eigenvalue derivatives.
!
!  =====================================================================
!  OPTIMIZATION: Uses DGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE DSTERF_DV(n, d, dd, e, ed, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  INTEGER, INTENT(IN) :: n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(INOUT) :: dd(ndir, n)
  DOUBLE PRECISION, INTENT(IN) :: ed(ndir, n-1)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, info_internal

!     .. Local Arrays ..
  DOUBLE PRECISION, ALLOCATABLE :: d_copy(:), e_copy(:), z(:,:), work(:)
  DOUBLE PRECISION, ALLOCATABLE :: AB(:,:), Temp(:,:), VtTdV(:,:)

!     .. External Subroutines ..
  EXTERNAL :: DSTEQR, DGEMM, DGBMV

!     .. Executable Statements ..

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  block
    DOUBLE PRECISION :: d0(n)
    DOUBLE PRECISION :: e0(max(1, n - 1))
    DOUBLE PRECISION :: dd_tmp(n)
    DOUBLE PRECISION :: ed_tmp(max(1, n - 1))
    d0(1:n) = d(1:n)
    IF (n > 1) e0(1:n-1) = e(1:n-1)
    DO idir = 1, ndir
      d(1:n) = d0
      IF (n > 1) e(1:n-1) = e0
      dd_tmp(1:n) = dd(idir, 1:n)
      IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
      CALL DSTERF_D(n, d, dd_tmp, e, ed_tmp, info)
      dd(idir, 1:n) = dd_tmp(1:n)
      IF (INFO /= 0) RETURN
    END DO
  end block

END SUBROUTINE DSTERF_DV
