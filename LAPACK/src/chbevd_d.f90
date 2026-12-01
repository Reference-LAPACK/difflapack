!  CHBEVD_D: Forward-mode differentiated DSBEV (Hermitian Banded storage)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real Hermitian banded matrix using the Giles formula.
!
!  =====================================================================
!  OPTIMIZATION: Uses CHBMV for Hermitian banded matrix-vector multiply.
!
!  Instead of expanding the banded derivative matrix to a full N×N
!  dense matrix for CGEMM, this implementation uses CHBMV for the
!  dA * V multiplication step directly on the banded storage.
!
!  Band storage format:
!  For UPLO='U': AB(kd+1+i-j, j) = A(i,j) for max(1,j-kd)<=i<=j
!  For UPLO='L': AB(1+i-j, j) = A(i,j) for j<=i<=min(n,j+kd)
!
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for Hermitian banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE CHBEVD_D(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
&                  work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, n, lwork, lrwork, liwork
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  COMPLEX, INTENT(INOUT) :: ab(ldab, *)
  COMPLEX, INTENT(IN) :: abd(ldab, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(lrwork), rworkd(lrwork)
  INTEGER :: iwork(liwork)

!     .. Parameters ..
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0), CZERO = (0.0E0, 0.0E0)
  REAL, PARAMETER :: DONE = 1.0E0, DZERO = 0.0E0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: CHBEVD, CGEMM, CHBMV, CHADAMARD

!     .. Executable Statements ..

  ! Call DSBEV
  CALL CHBEVD(JOBZ, UPLO, N, KD, AB, LDAB, W, Z, LDZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) RETURN

  ! Compute Temp = dA * V using CHBMV (Hermitian banded matrix-vector multiply)
  ! ABD is in Hermitian banded storage, so CHBMV works directly
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL CHBMV(UPLO, N, KD, CONE, ABD, LDAB, Z(1,j), 1, CZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp (= V^T * dA * V)
  ALLOCATE(VtTdV(N, N))
  CALL CGEMM('C', 'N', N, N, N, CONE, Z, LDZ, Temp, N, CZERO, VtTdV, N)

  ! Eigenvalue derivatives: dλ_i = (V^T * dA * V)_{ii}
  DO i = 1, N
    WD(i) = REAL(VtTdV(i, i))
  END DO

  ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
  ALLOCATE(Fmat(N, N))
  Fmat = CZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = CMPLX(1.0E0 / (W(j) - W(i)), 0.0E0)
    END DO
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * dA * V))
  ALLOCATE(FVtTdV(N, N))
  CALL CHADAMARD('N', 'N', N, N, CONE, Fmat, N, VtTdV, N, CZERO, FVtTdV, N)
  CALL CGEMM('N', 'N', N, N, N, CONE, Z, LDZ, FVtTdV, N, CZERO, ZD, LDZ)

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE CHBEVD_D
