!  CHEEVD_DV: vector-direction forward mode for CHEEVD (one primal CHEEVD).
!
!  =====================================================================
SUBROUTINE CHEEVD_DV(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, lrwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  COMPLEX, INTENT(INOUT) :: a(lda, *), ad(ndir, n, lda)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LRWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir
  INTEGER :: i, j, lwmin, lrwmin, liwmin
  LOGICAL :: wantz, lquery

  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: v, vhad, vhadv, fvhadv, ad_tmp

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: SZERO = 0.0E0
  REAL, PARAMETER :: SONE = 1.0E0

  LOGICAL :: LSAME
  EXTERNAL :: CHEEVD, CGEMM, CHADAMARD, LSAME, CLACPY

  IF (N < 0) THEN
    INFO = -3
    RETURN
  END IF
  IF (NDIR < 1) THEN
    INFO = -18
    RETURN
  END IF
  WANTZ = LSAME(JOBZ, 'V')
  IF (N <= 1) THEN
    LWMIN = 1
    LRWMIN = 1
    LIWMIN = 1
  ELSE IF (WANTZ) THEN
    LWMIN = 2 * N + N**2
    LRWMIN = 1 + 5 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  ELSE
    LWMIN = N + 1
    LRWMIN = N
    LIWMIN = 1
  END IF
  lquery = (LWORK == -1 .OR. LRWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -8
      RETURN
    END IF
    IF (LRWORK < LRWMIN) THEN
      INFO = -10
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -12
      RETURN
    END IF
  END IF

  ALLOCATE(ALOCAL(N, N), V(N, N), Fmat(N, N), AD_full(N, N), &
       VhAd(N, N), VhAdV(N, N), FVhAdV(N, N), ad_tmp(N, N))
  CALL CLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL CHEEVD(JOBZ, UPLO, N, ALOCAL, N, W, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL, V, Fmat, AD_full, VhAd, VhAdV, FVhAdV)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(ALOCAL, V, Fmat, AD_full, VhAd, VhAdV, FVhAdV)
    RETURN
  END IF

  CALL CLACPY('A', N, N, ALOCAL, N, V, N)
  CALL CLACPY('A', N, N, V, N, A, LDA)

  Fmat = CZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = CMPLX(SONE / (W(j) - W(i)), SZERO)
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    IF (LSAME(UPLO, 'L')) THEN
      DO j = 1, N
        DO i = j, N
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = CONJG(ad(idir, i, j))
        END DO
      END DO
    ELSE
      DO j = 1, N
        DO i = 1, j
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = CONJG(ad(idir, i, j))
        END DO
      END DO
    END IF

    CALL CGEMM('C', 'N', N, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, N)
    CALL CGEMM('N', 'N', N, N, N, CONE, VhAd, N, V, N, CZERO, VhAdV, N)

    DO i = 1, N
      wd(idir, i) = REAL(VhAdV(i, i))
    END DO

    CALL CHADAMARD('N', 'N', N, N, CONE, Fmat, N, VhAdV, N, CZERO, FVhAdV, N)
    CALL CGEMM('N', 'N', N, N, N, CONE, V, N, FVhAdV, N, CZERO, ad_tmp, N)
    DO j = 1, N
      DO i = 1, N
        ad(idir, i, j) = ad_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, V, Fmat, AD_full, VhAd, VhAdV, FVhAdV, ad_tmp)

END SUBROUTINE CHEEVD_DV
