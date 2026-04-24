!  SSYEV_D: Forward-mode differentiated SSYEV (Single precision)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric matrix using the Giles formula.
!
!  For symmetric A with eigendecomposition A = V * D * V^T:
!    dW = diag(V^T * dA * V)           -- eigenvalue derivatives
!    dV = V * (F ⊙ (V^T * dA * V))     -- eigenvector derivatives
!  where F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
!
!  =====================================================================
SUBROUTINE SSYEV_D(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: a(lda, *), ad(lda, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  REAL :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  REAL, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: SSYEV, SGEMM, SHADAMARD, LSAME, SLACPY

!     .. Executable Statements ..

  IF (N < 0) THEN
    INFO = -3
    RETURN
  END IF
  IF (LWORK /= -1 .AND. LWORK < MAX(1, 3 * N - 1)) THEN
    INFO = -11
    RETURN
  END IF

  ! Make AD into a full symmetric matrix
  ALLOCATE(AD_full(N, N))
  IF (LSAME(UPLO, 'L')) THEN
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = AD(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = AD(i, j)
      END DO
    END DO
  END IF

  ! Call SSYEV to compute eigenvalues and eigenvectors
  CALL SSYEV(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, N))
  CALL SLACPY('A', N, N, A, LDA, V, N)

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0e0 / (W(j) - W(i))
      END IF
    END DO
  END DO

  ! Compute V^T * AD_full
  ALLOCATE(VtAd(N, N))
  CALL SGEMM('T', 'N', N, N, N, 1.0e0, V, N, AD_full, N, 0.0e0, VtAd, N)

  ! Compute (V^T * AD_full) * V
  ALLOCATE(VtAdV(N, N))
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, VtAd, N, V, N, 0.0e0, VtAdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    WD(i) = VtAdV(i, i)
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtAdV(N, N))
  CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtAdV, N, 0.0e0, FVtAdV, N)
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, V, N, FVtAdV, N, 0.0e0, AD, LDA)

  DEALLOCATE(AD_full, V, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE SSYEV_D

