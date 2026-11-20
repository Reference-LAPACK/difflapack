!  SSYEVR_DV: vector-direction forward mode for SSYEVR (one primal SSYEVR).
!
!  =====================================================================
SUBROUTINE SSYEVR_DV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
     abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, &
     liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, liwork, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: isuppz(2 * n), iwork(*)
  REAL, INTENT(INOUT) :: a(lda, n)
  REAL, INTENT(IN) :: ad(ndir, n, lda)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin
  LOGICAL :: lquery

!     .. Local Arrays ..
  REAL, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  REAL, DIMENSION(:, :), ALLOCATABLE :: vtad, vtadv, fvtadv, zd_tmp

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: SSYEVR, SGEMM, SHADAMARD, LSAME, SLACPY
!     .. Executable Statements ..

  LWMIN = MAX(1, 26 * N)
  LIWMIN = MAX(1, 10 * N)
  lquery = (LWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -18
      M = 0
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -20
      M = 0
      RETURN
    END IF
  END IF

  ALLOCATE(ALOCAL(N, N))
  CALL SLACPY('A', N, N, A, LDA, ALOCAL, N)
  IF (LSAME(UPLO, 'L')) THEN
    DO j = 1, N
      DO i = j + 1, N
        ALOCAL(j, i) = ALOCAL(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, j - 1
        ALOCAL(j, i) = ALOCAL(i, j)
      END DO
    END DO
  END IF

  CALL SSYEVR(JOBZ, RANGE, UPLO, N, ALOCAL, N, VL, VU, IL, IU, &
       ABSTOL, M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  CALL SLACPY('A', N, N, ALOCAL, N, A, LDA)

  ALLOCATE(Fmat(M, M))
  Fmat = 0.0e0
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0e0 * EPSILON(1.0e0) * MAX(ABS(W(i)), ABS(W(j)), 1.0e0)) THEN
          Fmat(i, j) = 1.0e0 / (W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(M, N), VtAdV(M, M), FVtAdV(M, M), AD_full(N, N), zd_tmp(N, M))

  DO idir = 1, ndir
    AD_full = 0.0e0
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

    CALL SGEMM('T', 'N', M, N, N, 1.0e0, Z, LDZ, AD_full, N, 0.0e0, VtAd, M)
    CALL SGEMM('N', 'N', M, M, N, 1.0e0, VtAd, M, Z, LDZ, 0.0e0, VtAdV, M)

    DO i = 1, M
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL SHADAMARD('N', 'N', M, M, 1.0e0, Fmat, M, VtAdV, M, 0.0e0, FVtAdV, M)
    CALL SGEMM('N', 'N', N, M, M, 1.0e0, Z, LDZ, FVtAdV, M, 0.0e0, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, AD_full, Fmat, VtAd, VtAdV, FVtAdV, zd_tmp)

END SUBROUTINE SSYEVR_DV
