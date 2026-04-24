!  ZHEEV_D: Forward-mode differentiated ZHEEV
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  complex Hermitian matrix using the Giles formula.
!
!  For Hermitian A with eigendecomposition A = V * D * V^H:
!    dW = Re(diag(V^H * dA * V))      -- eigenvalue derivatives (real)
!    dV = V * (F ⊙ (V^H * dA * V))    -- eigenvector derivatives (complex)
!  where F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
!
!  Interface matches ZHEEV with additional derivative arrays:
!    A, AD   - input matrix and derivative direction (AD becomes eigenvector derivatives)
!    W, WD   - eigenvalues (real) and their derivatives (real)
!
!  =====================================================================
SUBROUTINE ZHEEV_D(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, n
  INTEGER, INTENT(OUT) :: info

  ! Array Arguments
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(INOUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16 :: work(*)
  COMPLEX*16 :: workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)

  ! Local Scalars
  INTEGER :: i, j

  ! Local Arrays
  COMPLEX*16, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  COMPLEX*16, DIMENSION(:,:), ALLOCATABLE :: VhAd, VhAdV, FVhAdV

  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0

  ! External Subroutines
  LOGICAL :: LSAME
  EXTERNAL :: ZHEEV, ZGEMM, ZHADAMARD, LSAME, ZLACPY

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

  ! Call ZHEEV to compute eigenvalues and eigenvectors
  ! On exit, A contains the orthonormal eigenvectors
  CALL ZHEEV(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, RWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors (A now contains V)
  ALLOCATE(V(N, N))
  CALL ZLACPY('A', N, N, A, LDA, V, N)

  ! Build F matrix: F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
  ALLOCATE(Fmat(N, N))
  Fmat = CZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = DCMPLX(DONE / (W(j) - W(i)), DZERO)
      END IF
    END DO
  END DO

  ! Compute V^H * AD_full (V^H is conjugate transpose)
  ! VhAd = V^H * AD_full  (N x N)
  ALLOCATE(VhAd(N, N))
  CALL ZGEMM('C', 'N', N, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, N)

  ! Compute (V^H * AD_full) * V
  ! VhAdV = VhAd * V  (N x N)
  ALLOCATE(VhAdV(N, N))
  CALL ZGEMM('N', 'N', N, N, N, CONE, VhAd, N, V, N, CZERO, VhAdV, N)

  ! Eigenvalue derivatives: WD = Re(diag(V^H * AD * V))
  ! For Hermitian matrices, eigenvalues are real, and their derivatives are real
  DO i = 1, N
    WD(i) = DBLE(VhAdV(i, i))
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^H * AD * V))
  ! First compute Hadamard product: F ⊙ VhAdV
  ALLOCATE(FVhAdV(N, N))
  CALL ZHADAMARD('N', 'N', N, N, CONE, Fmat, N, VhAdV, N, CZERO, FVhAdV, N)

  ! Then compute V * (F ⊙ VhAdV) -> AD (eigenvector derivatives)
  CALL ZGEMM('N', 'N', N, N, N, CONE, V, N, FVhAdV, N, CZERO, AD, LDA)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE ZHEEV_D








