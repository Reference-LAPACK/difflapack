!  DSYEV_DV: vector-direction forward mode for DSYEV (one primal DSYEV).
!
!  =====================================================================
SUBROUTINE DSYEV_DV(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, n), ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: v, vtad, vtadv, fvtadv
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ad_out

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSYEV, DGEMM, DHADAMARD, LSAME, DLACPY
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
    INFO = -13
    RETURN
  END IF
  IF (LWORK /= -1 .AND. LWORK < MAX(1, 3 * N - 1)) THEN
    INFO = -8
    RETURN
  END IF

  ALLOCATE(ALOCAL(N, N), V(N, N), Fmat(N, N), AD_full(N, N), &
       VtAd(N, N), VtAdV(N, N), FVtAdV(N, N), AD_out(N, N))
  CALL DLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL DSYEV(JOBZ, UPLO, N, ALOCAL, N, W, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV)
    RETURN
  END IF
  IF (LWORK == -1) THEN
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
    AD_full = 0.0_wp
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
    CALL DGEMM('N', 'N', N, N, N, 1.0_wp, V, N, FVtAdV, N, 0.0_wp, AD_out, N)
    DO j = 1, N
      DO i = 1, N
        ad(idir, i, j) = AD_out(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV, AD_out)

END SUBROUTINE DSYEV_DV
