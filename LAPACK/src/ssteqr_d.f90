!  SSTEQR_D: Forward-mode differentiated SSTEQR (Double precision, Tridiagonal, QR)
!
!  =====================================================================
!  OPTIMIZATION: Uses SGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE SSTEQR_D(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: ldz, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: d(*), e(*), z(ldz, *), zd(ldz, *)
  REAL, INTENT(INOUT) :: dd(*), ed(*)
  REAL :: work(*), workd(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: SSTEQR, SGEMM, SGBMV, SHADAMARD

!     .. Executable Statements ..

  CALL SSTEQR(COMPZ, N, D, E, Z, LDZ, WORK, INFO)
  IF (INFO /= 0) RETURN

  ! Store dA in banded format
  ALLOCATE(AB(LDAB, N))
  AB = ZERO
  DO j = 1, N
    AB(2, j) = DD(j)
  END DO
  DO j = 2, N
    AB(1, j) = ED(j-1)
  END DO
  DO j = 1, N-1
    AB(3, j) = ED(j)
  END DO

  ! Compute Temp = dA * V using SGBMV
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL SGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(N, N))
  CALL SGEMM('T', 'N', N, N, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, N)

  ! Eigenvalue derivatives (D now contains eigenvalues)
  DO i = 1, N
    DD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = ZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = ONE / (D(j) - D(i))
    END DO
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtTdV(N, N))
  CALL SHADAMARD('N', 'N', N, N, ONE, Fmat, N, VtTdV, N, ZERO, FVtTdV, N)
  CALL SGEMM('N', 'N', N, N, N, ONE, Z, LDZ, FVtTdV, N, ZERO, ZD, LDZ)

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE SSTEQR_D
