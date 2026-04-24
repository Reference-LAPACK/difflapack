!  DSBEV_D: Forward-mode differentiated DSBEV (Symmetric Banded storage)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric banded matrix using the Giles formula.
!
!  =====================================================================
!  OPTIMIZATION: Uses DSBMV for symmetric banded matrix-vector multiply.
!
!  Instead of expanding the banded derivative matrix to a full N×N
!  dense matrix for DGEMM, this implementation uses DSBMV for the
!  dA * V multiplication step directly on the banded storage.
!
!  Band storage format:
!  For UPLO='U': AB(kd+1+i-j, j) = A(i,j) for max(1,j-kd)<=i<=j
!  For UPLO='L': AB(1+i-j, j) = A(i,j) for j<=i<=min(n,j+kd)
!
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE DSBEV_D(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
&                  work, workd, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *)
  DOUBLE PRECISION, INTENT(IN) :: abd(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Parameters ..
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: DSBEV, DGEMM, DSBMV, DHADAMARD

!     .. Executable Statements ..

  ! Call DSBEV
  CALL DSBEV(JOBZ, UPLO, N, KD, AB, LDAB, W, Z, LDZ, WORK, INFO)
  
  IF (INFO /= 0) RETURN

  ! Compute Temp = dA * V using DSBMV (symmetric banded matrix-vector multiply)
  ! ABD is in symmetric banded storage, so DSBMV works directly
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL DSBMV(UPLO, N, KD, ONE, ABD, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp (= V^T * dA * V)
  ALLOCATE(VtTdV(N, N))
  CALL DGEMM('T', 'N', N, N, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, N)

  ! Eigenvalue derivatives: dλ_i = (V^T * dA * V)_{ii}
  DO i = 1, N
    WD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
  ALLOCATE(Fmat(N, N))
  Fmat = ZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = ONE / (W(j) - W(i))
    END DO
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * dA * V))
  ALLOCATE(FVtTdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, ONE, Fmat, N, VtTdV, N, ZERO, FVtTdV, N)
  CALL DGEMM('N', 'N', N, N, N, ONE, Z, LDZ, FVtTdV, N, ZERO, ZD, LDZ)

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE DSBEV_D
