!  DSTEV_D: Forward-mode differentiated DSTEV (Symmetric Tridiagonal)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric tridiagonal matrix using the Giles formula.
!
!  =====================================================================
!  OPTIMIZATION: Uses DGBMV for banded matrix-vector multiply.
!
!  Instead of expanding the tridiagonal derivative matrix to a full N×N
!  dense matrix for DGEMM, this implementation stores dA in banded format
!  and uses DGBMV for the dA * V multiplication step.
!
!  For tridiagonal matrices:
!    - KL = 1 (one subdiagonal), KU = 1 (one superdiagonal)
!    - LDAB = KL + KU + 1 = 3
!    - Banded storage: AB(1,j)=E(j-1), AB(2,j)=D(j), AB(3,j)=E(j)
!
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE DSTEV_D(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: ldz, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(INOUT) :: dd(*), ed(*)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: DSTEV, DGEMM, DGBMV, DHADAMARD

!     .. Executable Statements ..

  CALL DSTEV(JOBZ, N, D, E, Z, LDZ, WORK, INFO)
  IF (INFO /= 0) RETURN

  ! Store dA in banded format
  ! AB(1,j) = superdiagonal: E(j-1) for j>=2
  ! AB(2,j) = diagonal: D(j)
  ! AB(3,j) = subdiagonal: E(j) for j<N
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

  ! Compute Temp = dA * V using DGBMV (banded matrix-vector multiply)
  ! For each eigenvector column
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL DGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp (= V^T * dA * V)
  ALLOCATE(VtTdV(N, N))
  CALL DGEMM('T', 'N', N, N, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, N)

  ! Eigenvalue derivatives: dλ_i = (V^T * dA * V)_{ii}
  DO i = 1, N
    DD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
  ALLOCATE(Fmat(N, N))
  Fmat = ZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = ONE / (D(j) - D(i))
    END DO
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * dA * V))
  ALLOCATE(FVtTdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, ONE, Fmat, N, VtTdV, N, ZERO, FVtTdV, N)
  CALL DGEMM('N', 'N', N, N, N, ONE, Z, LDZ, FVtTdV, N, ZERO, ZD, LDZ)

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE DSTEV_D
