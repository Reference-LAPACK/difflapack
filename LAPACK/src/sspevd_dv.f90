!  SSPEVD_DV: vector-direction forward mode for SSPEVD (one primal SSPEVD).
!
!  =====================================================================
SUBROUTINE SSPEVD_DV(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, &
     lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: ap(*)
  REAL, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir, i, j, k

  REAL, DIMENSION(:), ALLOCATABLE :: aplocal
  REAL, DIMENSION(:, :), ALLOCATABLE :: ad_full, fmat, vtad, vtadv, fvtadv

  LOGICAL :: LSAME
  EXTERNAL :: SSPEVD, SGEMM, SHADAMARD, LSAME

  k = n*(n + 1) / 2
  ALLOCATE(APLOCAL(k))
  DO i = 1, k
    APLOCAL(i) = AP(i)
  END DO
  CALL SSPEVD(JOBZ, UPLO, N, APLOCAL, W, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(APLOCAL)
    RETURN
  END IF

  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    DO i = 1, k
      AP(i) = APLOCAL(i)
    END DO
    DEALLOCATE(APLOCAL)
    RETURN
  END IF

  DO i = 1, k
    AP(i) = APLOCAL(i)
  END DO

  ALLOCATE(Fmat(N, N))
  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0e0 * EPSILON(1.0e0) * MAX(ABS(W(i)), ABS(W(j)), 1.0e0)) THEN
          Fmat(i, j) = 1.0e0 / (W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(N, N), VtAdV(N, N), FVtAdV(N, N), AD_full(N, N))

  DO idir = 1, ndir
    AD_full = 0.0e0
    k = 1
    IF (LSAME(UPLO, 'U')) THEN
      DO j = 1, N
        DO i = 1, j
          AD_full(i, j) = APD(idir, k)
          AD_full(j, i) = APD(idir, k)
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, N
        DO i = j, N
          AD_full(i, j) = APD(idir, k)
          AD_full(j, i) = APD(idir, k)
          k = k + 1
        END DO
      END DO
    END IF

    CALL SGEMM('T', 'N', N, N, N, 1.0e0, Z, LDZ, AD_full, N, 0.0e0, VtAd, N)
    CALL SGEMM('N', 'N', N, N, N, 1.0e0, VtAd, N, Z, LDZ, 0.0e0, VtAdV, N)

    DO i = 1, N
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtAdV, N, 0.0e0, FVtAdV, N)
    CALL SGEMM('N', 'N', N, N, N, 1.0e0, Z, LDZ, FVtAdV, N, 0.0e0, zd(idir, 1, 1), LDZ)
  END DO

  DEALLOCATE(APLOCAL, Fmat, VtAd, VtAdV, FVtAdV, AD_full)

END SUBROUTINE SSPEVD_DV
