!  DSPEVD_DV: vector-direction forward mode for DSPEVD (one primal DSPEVD).
!
!  =====================================================================
SUBROUTINE DSPEVD_DV(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, &
     lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, k
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: aplocal
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ad_full, fmat
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: vtad, vtadv, fvtadv

!     .. External Subroutines ..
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
  Fmat = 0.0_wp
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0_wp * EPSILON(1.0_wp) * MAX(ABS(W(i)), ABS(W(j)), 1.0_wp)) THEN
          Fmat(i, j) = 1.0_wp / (W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(N, N), VtAdV(N, N), FVtAdV(N, N), AD_full(N, N))

  DO idir = 1, ndir
    AD_full = 0.0_wp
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

    CALL DGEMM('T', 'N', N, N, N, 1.0_wp, Z, LDZ, AD_full, N, 0.0_wp, VtAd, N)
    CALL DGEMM('N', 'N', N, N, N, 1.0_wp, VtAd, N, Z, LDZ, 0.0_wp, VtAdV, N)

    DO i = 1, N
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL DHADAMARD('N', 'N', N, N, 1.0_wp, Fmat, N, VtAdV, N, 0.0_wp, FVtAdV, N)
    CALL DGEMM('N', 'N', N, N, N, 1.0_wp, Z, LDZ, FVtAdV, N, 0.0_wp, zd(idir, 1, 1), LDZ)
  END DO

  DEALLOCATE(APLOCAL, Fmat, VtAd, VtAdV, FVtAdV, AD_full)

END SUBROUTINE DSPEVD_DV
