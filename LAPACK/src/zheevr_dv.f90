!  ZHEEVR_DV: vector-direction forward mode for ZHEEVR (one primal ZHEEVR).
!
!  =====================================================================
SUBROUTINE ZHEEVR_DV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, lwork, lrwork, liwork, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(INOUT) :: ad(ndir, n, lda)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, n)
  COMPLEX*16, INTENT(OUT) :: zd(ndir, n, ldz)
  INTEGER :: isuppz(*)
  COMPLEX*16 :: work(*)
  COMPLEX*16 :: workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(MAX(1, LRWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER, INTENT(IN) :: ndir
  INTEGER :: idir
  INTEGER :: i, j, lwmin, lrwmin, liwmin
  LOGICAL :: lquery

  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: v, vhad, vhadv, fvhadv, zd_tmp

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0

  LOGICAL :: LSAME
  EXTERNAL :: ZHEEVR, ZGEMM, ZHADAMARD, LSAME, ZLACPY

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
  CALL ZLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL ZHEEVR(JOBZ, RANGE, UPLO, N, ALOCAL, N, VL, VU, IL, IU, ABSTOL, M, W, &
       Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  CALL ZLACPY('A', N, N, ALOCAL, N, A, LDA)

  ALLOCATE(V(N, M))
  CALL ZLACPY('A', N, M, Z, LDZ, V, N)

  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0D0 * EPSILON(1.0D0) * MAX(ABS(W(i)), ABS(W(j)), 1.0D0)) THEN
          Fmat(i, j) = DCMPLX(DONE / (W(j) - W(i)), DZERO)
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

    CALL ZGEMM('C', 'N', M, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, M)
    CALL ZGEMM('N', 'N', M, M, N, CONE, VhAd, M, V, N, CZERO, VhAdV, M)

    DO i = 1, M
      wd(idir, i) = DBLE(VhAdV(i, i))
    END DO

    CALL ZHADAMARD('N', 'N', M, M, CONE, Fmat, M, VhAdV, M, CZERO, FVhAdV, M)
    CALL ZGEMM('N', 'N', N, M, M, CONE, V, N, FVhAdV, M, CZERO, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, V, Fmat, VhAd, VhAdV, FVhAdV, AD_full, zd_tmp)

END SUBROUTINE ZHEEVR_DV
