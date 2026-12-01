!  DSPEVX_DV: vector-direction forward mode for DSPEVX (one primal DSPEVX).
!
!  =====================================================================
SUBROUTINE DSPEVX_DV(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, &
     abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, ldz, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5 * n), ifail(n)
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(8 * n), workd(ndir, 8 * n)

  INTEGER :: idir, i, j, k

  DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: aplocal
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ad_full, fmat, vtad, vtadv, fvtadv, zd_tmp

  LOGICAL :: LSAME
  EXTERNAL :: DSPEVX, DGEMM, DHADAMARD, LSAME

  k = n*(n + 1) / 2
  ALLOCATE(APLOCAL(k))
  DO i = 1, k
    APLOCAL(i) = AP(i)
  END DO
  CALL DSPEVX(JOBZ, RANGE, UPLO, N, APLOCAL, VL, VU, IL, IU, &
       ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(APLOCAL)
    RETURN
  END IF

  DO i = 1, k
    AP(i) = APLOCAL(i)
  END DO

  ALLOCATE(Fmat(M, M))
  Fmat = 0.0d0
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0d0 * EPSILON(1.0d0) * MAX(ABS(W(i)), ABS(W(j)), 1.0d0)) THEN
          Fmat(i, j) = 1.0d0 / (W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(M, N), VtAdV(M, M), FVtAdV(M, M), AD_full(N, N), zd_tmp(N, M))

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

    CALL DGEMM('T', 'N', M, N, N, 1.0d0, Z, LDZ, AD_full, N, 0.0d0, VtAd, M)
    CALL DGEMM('N', 'N', M, M, N, 1.0d0, VtAd, M, Z, LDZ, 0.0d0, VtAdV, M)

    DO i = 1, M
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL DHADAMARD('N', 'N', M, M, 1.0d0, Fmat, M, VtAdV, M, 0.0d0, FVtAdV, M)
    CALL DGEMM('N', 'N', N, M, M, 1.0d0, Z, LDZ, FVtAdV, M, 0.0d0, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(APLOCAL, Fmat, VtAd, VtAdV, FVtAdV, AD_full, zd_tmp)

END SUBROUTINE DSPEVX_DV
