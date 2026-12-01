!  ZHBEVD_D: Forward-mode differentiated DSBEV (Hermitian Banded storage)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real Hermitian banded matrix using the Giles formula.
!
!  =====================================================================
!  OPTIMIZATION: Uses ZHBMV for Hermitian banded matrix-vector multiply.
!
!  Instead of expanding the banded derivative matrix to a full N×N
!  dense matrix for ZGEMM, this implementation uses ZHBMV for the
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
SUBROUTINE ZHBEVD_D(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
&                  work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, n, lwork, lrwork, liwork
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *)
  COMPLEX*16, INTENT(IN) :: abd(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(lrwork), rworkd(lrwork)
  INTEGER :: iwork(liwork)

!     .. Parameters ..
  COMPLEX*16, PARAMETER :: CONE = (1.0d0, 0.0d0), CZERO = (0.0d0, 0.0d0)
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0d0, DZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  COMPLEX*16, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: ZHBEVD, ZGEMM, ZHBMV, ZHADAMARD

!     .. Executable Statements ..

  ! Call DSBEV
  CALL ZHBEVD(JOBZ, UPLO, N, KD, AB, LDAB, W, Z, LDZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) RETURN

  ! Compute Temp = dA * V using ZHBMV (Hermitian banded matrix-vector multiply)
  ! ABD is in Hermitian banded storage, so ZHBMV works directly
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL ZHBMV(UPLO, N, KD, CONE, ABD, LDAB, Z(1,j), 1, CZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp (= V^T * dA * V)
  ALLOCATE(VtTdV(N, N))
  CALL ZGEMM('C', 'N', N, N, N, CONE, Z, LDZ, Temp, N, CZERO, VtTdV, N)

  ! Eigenvalue derivatives: dλ_i = (V^T * dA * V)_{ii}
  DO i = 1, N
    WD(i) = DBLE(VtTdV(i, i))
  END DO

  ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
  ALLOCATE(Fmat(N, N))
  Fmat = CZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = DCMPLX(1.0d0 / (W(j) - W(i)), 0.0d0)
    END DO
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * dA * V))
  ALLOCATE(FVtTdV(N, N))
  CALL ZHADAMARD('N', 'N', N, N, CONE, Fmat, N, VtTdV, N, CZERO, FVtTdV, N)
  CALL ZGEMM('N', 'N', N, N, N, CONE, Z, LDZ, FVtTdV, N, CZERO, ZD, LDZ)

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE ZHBEVD_D
