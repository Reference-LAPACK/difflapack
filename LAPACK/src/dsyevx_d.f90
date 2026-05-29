!  DSYEVX_D: Forward-mode differentiated DSYEVX (Expert driver with range selection)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric matrix using the Giles formula.
!
!  For symmetric A with eigendecomposition A = V * D * V^T:
!    dW = diag(V^T * dA * V)           -- eigenvalue derivatives
!    dV = V * (F ⊙ (V^T * dA * V))     -- eigenvector derivatives
!  where F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
!
!  Interface matches DSYEVX with additional derivative arrays.
!
!  =====================================================================
SUBROUTINE DSYEVX_D(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
& abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, lwork, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(*), ifail(*)
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j, lwmin
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ALOCAL, AD_full, Fmat
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSYEVX, DGEMM, DHADAMARD, LSAME

!     .. Executable Statements ..

  ! Derivatives require eigenvectors.
  IF (.NOT. LSAME(JOBZ, 'V')) THEN
    INFO = -1
    M = 0
    RETURN
  END IF

  IF (N <= 1) THEN
    LWMIN = 1
  ELSE
    LWMIN = 8 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -21
    M = 0
    RETURN
  END IF

  ! Copy A to local array (DSYEVX destroys input)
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

  ! Call DSYEVX to compute eigenvalues and eigenvectors
  CALL DSYEVX(JOBZ, RANGE, UPLO, N, ALOCAL, N, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, LWORK, IWORK, IFAIL, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL, AD_full)
    RETURN
  END IF

  ! Build F matrix: F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j
  ALLOCATE(Fmat(M, M))
  Fmat = 0.0_wp
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = 1.0_wp / (W(j) - W(i))
      END IF
    END DO
  END DO

  ! Compute V^T * AD_full using transpose
  ALLOCATE(VtAd(M, N))
  CALL DGEMM('T', 'N', M, N, N, 1.0_wp, Z, LDZ, AD_full, N, 0.0_wp, VtAd, M)

  ! Compute (V^T * AD_full) * V
  ALLOCATE(VtAdV(M, M))
  CALL DGEMM('N', 'N', M, M, N, 1.0_wp, VtAd, M, Z, LDZ, 0.0_wp, VtAdV, M)

  ! Eigenvalue derivatives: WD = diag(V^T * AD * V)
  DO i = 1, M
    WD(i) = VtAdV(i, i)
  END DO

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * AD * V))
  ALLOCATE(FVtAdV(M, M))
  CALL DHADAMARD('N', 'N', M, M, 1.0_wp, Fmat, M, VtAdV, M, 0.0_wp, FVtAdV, M)

  ! Compute V * (F ⊙ VtAdV) -> ZD (eigenvector derivatives)
  CALL DGEMM('N', 'N', N, M, M, 1.0_wp, Z, LDZ, FVtAdV, M, 0.0_wp, ZD, LDZ)

  ! Cleanup
  DEALLOCATE(ALOCAL, AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE DSYEVX_D


