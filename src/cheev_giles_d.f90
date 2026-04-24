!  CHEEV_D: Forward-mode differentiated CHEEV (single precision complex)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  complex Hermitian matrix using the Giles formula.
!
!  For Hermitian A with eigendecomposition A = V * D * V^H:
!    dW = Re(diag(V^H * dA * V))      -- eigenvalue derivatives (real)
!    dV = V * (F ⊙ (V^H * dA * V))    -- eigenvector derivatives (complex)
!  where F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
!
!  =====================================================================
SUBROUTINE CHEEV_D(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, n
  INTEGER, INTENT(OUT) :: info

  ! Array Arguments
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(INOUT) :: ad(lda, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX :: work(*)
  COMPLEX :: workd(*)
  REAL :: rwork(*), rworkd(*)

  ! Local Scalars
  INTEGER :: i, j

  ! Local Arrays
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: VhAd, VhAdV, FVhAdV

  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: SZERO = 0.0E0
  REAL, PARAMETER :: SONE = 1.0E0

  ! External Subroutines
  LOGICAL :: LSAME
  EXTERNAL :: CHEEV, CGEMM, CHADAMARD, LSAME, CLACPY

  IF (N < 0) THEN
    INFO = -3
    RETURN
  END IF
  IF (LWORK /= -1 .AND. LWORK < MAX(1, 2 * N - 1)) THEN
    INFO = -11
    RETURN
  END IF

  ! Make AD into a full Hermitian matrix
  ALLOCATE(AD_full(N, N))
  IF (LSAME(UPLO, 'L')) THEN
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = CONJG(AD(i, j))
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = CONJG(AD(i, j))
      END DO
    END DO
  END IF

  ! Call CHEEV to compute eigenvalues and eigenvectors
  CALL CHEEV(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, RWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, N))
  CALL CLACPY('A', N, N, A, LDA, V, N)

  ! Build F matrix: F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
  ALLOCATE(Fmat(N, N))
  Fmat = CZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = CMPLX(SONE / (W(j) - W(i)), SZERO)
      END IF
    END DO
  END DO

  ! Compute V^H * AD_full
  ALLOCATE(VhAd(N, N))
  CALL CGEMM('C', 'N', N, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, N)

  ! Compute (V^H * AD_full) * V
  ALLOCATE(VhAdV(N, N))
  CALL CGEMM('N', 'N', N, N, N, CONE, VhAd, N, V, N, CZERO, VhAdV, N)

  ! Eigenvalue derivatives: WD = Re(diag(V^H * AD * V))
  DO i = 1, N
    WD(i) = REAL(VhAdV(i, i))
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^H * AD * V))
  ALLOCATE(FVhAdV(N, N))
  CALL CHADAMARD('N', 'N', N, N, CONE, Fmat, N, VhAdV, N, CZERO, FVhAdV, N)

  ! Compute V * (F ⊙ VhAdV) -> AD
  CALL CGEMM('N', 'N', N, N, N, CONE, V, N, FVhAdV, N, CZERO, AD, LDA)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE CHEEV_D








