!  DSYEVD_DV: Vector forward mode for DSYEVD (Divide and Conquer).
!
!  Same Giles eigen-derivative formulas as DSYEVD_D, for several tangent
!  directions in one call.  For symmetric A = V * D * V^T:
!    dW = diag(V^T * dA * V)           -- eigenvalue derivatives
!    dV = V * (F ⊙ (V^T * dA * V))     -- eigenvector derivatives
!  where F(i,j) = 1/(λj - λi) for i≠j, 0 for i=j.
!
!  Implementation: one primal DSYEVD on a local copy of A; eigenvectors V
!  are written to A on exit (like DSYEVD_D).  For each idir = 1..ndir, the
!  slice ad(idir, :, :) is expanded to full symmetric dA, the same algebra as
!  in DSYEVD_D runs, wd(idir, :) receives dλ and ad(idir, :, :) is overwritten
!  with the corresponding dV in packed storage (UPLO triangle).
!
!  Extra arguments vs DSYEVD_D:
!    NDIR            number of tangent directions
!    ad(ndir, lda, n)  input tangents per direction; columns of WD and WORKD
!                    use the trailing dimension ndir
!
!  =====================================================================
SUBROUTINE DSYEVD_DV(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, &
     iwork, liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin
  LOGICAL :: lquery
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: v, vtad, vtadv, fvtadv
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ad_out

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
  IF (NDIR < 1) THEN
    INFO = -15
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
      INFO = -8
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -10
      RETURN
    END IF
  END IF

  ALLOCATE(ALOCAL(N, N), V(N, N), Fmat(N, N), AD_full(N, N), &
       VtAd(N, N), VtAdV(N, N), FVtAdV(N, N), AD_out(LDA, N))
  CALL DLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL DSYEVD(JOBZ, UPLO, N, ALOCAL, N, W, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV)
    RETURN
  END IF

  CALL DLACPY('A', N, N, ALOCAL, N, V, N)
  CALL DLACPY('A', N, N, V, N, A, LDA)

  Fmat = 0.0_wp
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0_wp / (W(j) - W(i))
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    IF (LSAME(UPLO, 'L')) THEN
      DO j = 1, N
        DO i = j, N
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = ad(idir, i, j)
        END DO
      END DO
    ELSE
      DO j = 1, N
        DO i = 1, j
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = ad(idir, i, j)
        END DO
      END DO
    END IF

    CALL DGEMM('T', 'N', N, N, N, 1.0_wp, V, N, AD_full, N, 0.0_wp, VtAd, N)
    CALL DGEMM('N', 'N', N, N, N, 1.0_wp, VtAd, N, V, N, 0.0_wp, VtAdV, N)

    DO i = 1, N
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL DHADAMARD('N', 'N', N, N, 1.0_wp, Fmat, N, VtAdV, N, 0.0_wp, FVtAdV, N)
    CALL DGEMM('N', 'N', N, N, N, 1.0_wp, V, N, FVtAdV, N, 0.0_wp, AD_out, LDA)
    DO j = 1, N
      DO i = 1, N
        ad(idir, i, j) = AD_out(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV, AD_out)

END SUBROUTINE DSYEVD_DV
