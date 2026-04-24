!  DSYEVD_D: Forward-mode differentiated DSYEVD (Divide and Conquer)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric matrix using the Giles formula.
!
!  For symmetric A with eigendecomposition A = V * D * V^T:
!    dW = diag(V^T * dA * V)           -- eigenvalue derivatives
!    dV = V * (F ⊙ (V^T * dA * V))     -- eigenvector derivatives
!  where F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
!
!  Interface matches DSYEVD with additional derivative arrays:
!    A, AD   - input matrix and derivative direction (AD becomes eigenvector derivatives on exit)
!    W, WD   - eigenvalues and their derivatives
!
!  =====================================================================
SUBROUTINE DSYEVD_D(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, &
&                   iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin
  LOGICAL :: lquery
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSYEVD, DGEMM, DHADAMARD, LSAME, DLACPY

!     .. Executable Statements ..

  ! Derivatives require eigenvectors.
  IF (.NOT. LSAME(JOBZ, 'V')) THEN
    INFO = -1
    RETURN
  END IF
  IF (N < 0) THEN
    INFO = -3
    RETURN
  END IF
  IF (N <= 1) THEN
    LWMIN = 1
    LIWMIN = 1
  ELSE
    LWMIN = 1 + 6 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  END IF
  lquery = (LWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -11
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -13
      RETURN
    END IF
  END IF

  ! Make AD into a full symmetric matrix (input is lower or upper triangle)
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

  ! Call DSYEVD to compute eigenvalues and eigenvectors
  ! On exit, A contains the orthonormal eigenvectors
  CALL DSYEVD(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors (A now contains V)
  ALLOCATE(V(N, N))
  CALL DLACPY('A', N, N, A, LDA, V, N)

  ! Build F matrix: F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
  ALLOCATE(Fmat(N, N))
  Fmat = 0.0_wp
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0_wp / (W(j) - W(i))
      END IF
    END DO
  END DO

  ! Compute V^T * AD_full using transpose (V is orthonormal, so V^(-1) = V^T)
  ALLOCATE(VtAd(N, N))
  CALL DGEMM('T', 'N', N, N, N, 1.0_wp, V, N, AD_full, N, 0.0_wp, VtAd, N)

  ! Compute (V^T * AD_full) * V
  ALLOCATE(VtAdV(N, N))
  CALL DGEMM('N', 'N', N, N, N, 1.0_wp, VtAd, N, V, N, 0.0_wp, VtAdV, N)

  ! Eigenvalue derivatives: WD = diag(V^T * AD * V)
  DO i = 1, N
    WD(i) = VtAdV(i, i)
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * AD * V))
  ALLOCATE(FVtAdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, 1.0_wp, Fmat, N, VtAdV, N, 0.0_wp, FVtAdV, N)

  ! Compute V * (F ⊙ VtAdV) -> AD (eigenvector derivatives)
  CALL DGEMM('N', 'N', N, N, N, 1.0_wp, V, N, FVtAdV, N, 0.0_wp, AD, LDA)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE DSYEVD_D



