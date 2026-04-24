!  DSYEVR_D: Forward-mode differentiated DSYEVR
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric matrix using the Giles formula.
!
!  For symmetric A with eigendecomposition A = V * D * V^T:
!    dW = diag(V^T * dA * V)           -- eigenvalue derivatives
!    dV = V * (F ⊙ (V^T * dA * V))     -- eigenvector derivatives
!  where F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
!
!  Interface matches DSYEVR with additional derivative arrays.
!
!  =====================================================================
SUBROUTINE DSYEVR_D(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
& abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, &
& liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, liwork, lwork, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: isuppz(*), iwork(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin
  LOGICAL :: lquery
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ALOCAL, AD_full, Fmat
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSYEVR, DGEMM, DHADAMARD, LSAME

!     .. Executable Statements ..

  ! This differentiated wrapper requires eigenvectors (JOBZ='V'), since the
  ! eigenvector/eigenvalue derivative formulas depend on Z.
  IF (.NOT. LSAME(JOBZ, 'V')) THEN
    INFO = -1
    M = 0
    RETURN
  END IF

  LWMIN = MAX(1, 26 * N)
  LIWMIN = MAX(1, 10 * N)
  lquery = (LWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -22
      M = 0
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -24
      M = 0
      RETURN
    END IF
  END IF

  ! Copy A to local array (DSYEVR destroys input)
  ALLOCATE(ALOCAL(N, N))
  DO j = 1, N
    DO i = 1, N
      ALOCAL(i, j) = A(i, j)
    END DO
  END DO

  ! Make AD into a full symmetric matrix
  ALLOCATE(AD_full(N, N))
  AD_full = 0.0_wp
  IF (LSAME(UPLO, 'L')) THEN
    ! Lower triangle stored - symmetrize
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = AD(i, j)
      END DO
    END DO
    ! Also symmetrize ALOCAL for DSYEVR
    DO j = 1, N
      DO i = j+1, N
        ALOCAL(j, i) = ALOCAL(i, j)
      END DO
    END DO
  ELSE
    ! Upper triangle stored - symmetrize
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = AD(i, j)
      END DO
    END DO
    ! Also symmetrize ALOCAL for DSYEVR
    DO j = 1, N
      DO i = 1, j-1
        ALOCAL(j, i) = ALOCAL(i, j)
      END DO
    END DO
  END IF

  ! Call DSYEVR to compute eigenvalues and eigenvectors
  CALL DSYEVR(JOBZ, RANGE, UPLO, N, ALOCAL, N, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, ISUPPZ, WORK, LWORK, &
&             IWORK, LIWORK, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL, AD_full)
    RETURN
  END IF

  ! Build F matrix: F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
  ! Guard against near-degenerate eigenvalues to avoid overflow/NaN
  ALLOCATE(Fmat(M, M))
  Fmat = 0.0_wp
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0_wp * EPSILON(1.0_wp) * MAX(ABS(W(i)), ABS(W(j)), 1.0_wp)) THEN
          Fmat(i, j) = 1.0_wp / (W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ! Compute V^T * AD_full using transpose (V is orthonormal, so V^(-1) = V^T)
  ! VtAd = V^T * AD_full  (M x N)
  ALLOCATE(VtAd(M, N))
  CALL DGEMM('T', 'N', M, N, N, 1.0_wp, Z, LDZ, AD_full, N, 0.0_wp, VtAd, M)

  ! Compute (V^T * AD_full) * V
  ! VtAdV = VtAd * V  (M x M)
  ALLOCATE(VtAdV(M, M))
  CALL DGEMM('N', 'N', M, M, N, 1.0_wp, VtAd, M, Z, LDZ, 0.0_wp, VtAdV, M)

  ! Eigenvalue derivatives: WD = diag(V^T * AD * V)
  DO i = 1, M
    WD(i) = VtAdV(i, i)
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * AD * V))
  ! First compute Hadamard product: F ⊙ VtAdV
  ALLOCATE(FVtAdV(M, M))
  CALL DHADAMARD('N', 'N', M, M, 1.0_wp, Fmat, M, VtAdV, M, 0.0_wp, FVtAdV, M)

  ! Then compute V * (F ⊙ VtAdV) -> ZD (eigenvector derivatives)
  CALL DGEMM('N', 'N', N, M, M, 1.0_wp, Z, LDZ, FVtAdV, M, 0.0_wp, ZD, LDZ)

  ! Cleanup
  DEALLOCATE(ALOCAL, AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE DSYEVR_D
