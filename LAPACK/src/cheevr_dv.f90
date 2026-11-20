!  CHEEVR_DV: vector-direction forward mode for CHEEVR (one primal CHEEVR).
!
!  =====================================================================
SUBROUTINE CHEEVR_DV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, lwork, lrwork, liwork, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(INOUT) :: ad(ndir, n, lda)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n)
  COMPLEX, INTENT(OUT) :: zd(ndir, n, ldz)
  INTEGER :: isuppz(*)
  COMPLEX :: work(*)
  COMPLEX :: workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LRWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER, INTENT(IN) :: ndir
  INTEGER :: idir
  INTEGER :: i, j, lwmin, lrwmin, liwmin
  LOGICAL :: lquery

  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: v, vhad, vhadv, fvhadv, zd_tmp

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)

  LOGICAL :: LSAME
  EXTERNAL :: CHEEVR, CGEMM, CHADAMARD, LSAME, CLACPY

  LWMIN = MAX(1, 2 * N)
  LRWMIN = MAX(1, 24 * N)
  LIWMIN = MAX(1, 10 * N)
  lquery = (LWORK == -1 .OR. LRWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -18
      M = 0
      RETURN
    END IF
    IF (LRWORK < LRWMIN) THEN
      INFO = -20
      M = 0
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -22
      M = 0
      RETURN
    END IF
  END IF

  ALLOCATE(ALOCAL(N, N))
  CALL CLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL CHEEVR(JOBZ, RANGE, UPLO, N, ALOCAL, N, VL, VU, IL, IU, ABSTOL, M, W, &
       Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  CALL CLACPY('A', N, N, ALOCAL, N, A, LDA)

  ALLOCATE(V(N, M))
  CALL CLACPY('A', N, M, Z, LDZ, V, N)

  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0E0 * EPSILON(1.0E0) * MAX(ABS(W(i)), ABS(W(j)), 1.0E0)) THEN
          Fmat(i, j) = CMPLX(1.0E0 / (W(j) - W(i)), 0.0E0)
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VhAd(M, N), VhAdV(M, M), FVhAdV(M, M), AD_full(N, N), zd_tmp(N, M))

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

    CALL CGEMM('C', 'N', M, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, M)
    CALL CGEMM('N', 'N', M, M, N, CONE, VhAd, M, V, N, CZERO, VhAdV, M)

    DO i = 1, M
      wd(idir, i) = REAL(VhAdV(i, i))
    END DO

    CALL CHADAMARD('N', 'N', M, M, CONE, Fmat, M, VhAdV, M, CZERO, FVhAdV, M)
    CALL CGEMM('N', 'N', N, M, M, CONE, V, N, FVhAdV, M, CZERO, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, V, Fmat, VhAd, VhAdV, FVhAdV, AD_full, zd_tmp)

END SUBROUTINE CHEEVR_DV
