!  SSYEVD_DV: vector-direction forward mode for SSYEVD (one primal SSYEVD).
!
!  =====================================================================
SUBROUTINE SSYEVD_DV(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, &
     iwork, liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: a(lda, *), ad(ndir, n, lda)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin
  LOGICAL :: wantz, lquery

!     .. Local Arrays ..
  REAL, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  REAL, DIMENSION(:, :), ALLOCATABLE :: v, vtad, vtadv, fvtadv, ad_tmp

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: SSYEVD, SGEMM, SHADAMARD, LSAME, SLACPY
!     .. Executable Statements ..

  IF (N < 0) THEN
    INFO = -3
    RETURN
  END IF
  IF (NDIR < 1) THEN
    INFO = -15
    RETURN
  END IF
  WANTZ = LSAME(JOBZ, 'V')
  IF (N <= 1) THEN
    LWMIN = 1
    LIWMIN = 1
  ELSE IF (WANTZ) THEN
    LWMIN = 1 + 6 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  ELSE
    LWMIN = 2 * N + 1
    LIWMIN = 1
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
       VtAd(N, N), VtAdV(N, N), FVtAdV(N, N), ad_tmp(N, N))
  CALL SLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL SSYEVD(JOBZ, UPLO, N, ALOCAL, N, W, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV)
    RETURN
  END IF

  CALL SLACPY('A', N, N, ALOCAL, N, V, N)
  CALL SLACPY('A', N, N, V, N, A, LDA)

  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0e0 / (W(j) - W(i))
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

    CALL SGEMM('T', 'N', N, N, N, 1.0e0, V, N, AD_full, N, 0.0e0, VtAd, N)
    CALL SGEMM('N', 'N', N, N, N, 1.0e0, VtAd, N, V, N, 0.0e0, VtAdV, N)

    DO i = 1, N
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtAdV, N, 0.0e0, FVtAdV, N)
    CALL SGEMM('N', 'N', N, N, N, 1.0e0, V, N, FVtAdV, N, 0.0e0, ad_tmp, N)
    DO j = 1, N
      DO i = 1, N
        ad(idir, i, j) = ad_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, V, Fmat, AD_full, VtAd, VtAdV, FVtAdV, ad_tmp)

END SUBROUTINE SSYEVD_DV
