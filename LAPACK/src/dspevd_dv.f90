!  DSPEVD_DV: vector-direction forward mode for DSPEVD.
!  =====================================================================
SUBROUTINE DSPEVD_DV(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, &
     work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, n, ndir, lwork, liwork
  INTEGER, INTENT(OUT) :: info

  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER :: iwork(liwork)

  INTEGER :: idir, i, j, k

  DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: aplocal
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ad_full, fmat, vtad, vtadv, fvtadv, zd_tmp

  LOGICAL :: LSAME
  EXTERNAL :: DSPEVD, DGEMM, DHADAMARD, LSAME

  k = n*(n + 1) / 2
  ALLOCATE(APLOCAL(k))
  DO i = 1, k
    APLOCAL(i) = AP(i)
  END DO
  CALL DSPEVD(JOBZ, UPLO, N, APLOCAL, W, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(APLOCAL)
    RETURN
  END IF

  DO i = 1, k
    AP(i) = APLOCAL(i)
  END DO

  ALLOCATE(Fmat(N, N))
  Fmat = 0.0d0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0d0 * EPSILON(1.0d0) * MAX(ABS(W(i)), ABS(W(j)), 1.0d0)) THEN
          Fmat(i, j) = 1.0d0 / (W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(N, N), VtAdV(N, N), FVtAdV(N, N), AD_full(N, N), zd_tmp(N, N))

  DO idir = 1, ndir
    AD_full = 0.0d0
    k = 1
    IF (LSAME(UPLO, 'U')) THEN
      DO j = 1, N
        DO i = 1, j
          AD_full(i, j) = APD(k, idir)
          AD_full(j, i) = APD(k, idir)
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, N
        DO i = j, N
          AD_full(i, j) = APD(k, idir)
          AD_full(j, i) = APD(k, idir)
          k = k + 1
        END DO
      END DO
    END IF

    CALL DGEMM('T', 'N', N, N, N, 1.0d0, Z, LDZ, AD_full, N, 0.0d0, VtAd, N)
    CALL DGEMM('N', 'N', N, N, N, 1.0d0, VtAd, N, Z, LDZ, 0.0d0, VtAdV, N)

    DO i = 1, N
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL DHADAMARD('N', 'N', N, N, 1.0d0, Fmat, N, VtAdV, N, 0.0d0, FVtAdV, N)
    CALL DGEMM('N', 'N', N, N, N, 1.0d0, Z, LDZ, FVtAdV, N, 0.0d0, zd_tmp, N)
    DO j = 1, N
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(APLOCAL, Fmat, VtAd, VtAdV, FVtAdV, AD_full, zd_tmp)

END SUBROUTINE DSPEVD_DV
