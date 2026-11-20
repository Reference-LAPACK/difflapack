!  ZHPSV_BV: Vector reverse for ZHPSV — per-direction ZHPTRS, then packed Hermitian A_bar.
!
!  =====================================================================
SUBROUTINE ZHPSV_BV(uplo, n, npack, nrhs, ap, adb, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, npack, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX*16, INTENT(IN) :: ap(*), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(ndir, npack)
  COMPLEX*16, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, ir, idir
  COMPLEX*16 :: btmp(ldb, nrhs)

  EXTERNAL :: ZHPTRS

  info = 0

  DO idir = 1, ndir
    DO ir = 1, nrhs
      DO i = 1, n
        btmp(i, ir) = bdb(idir, i, ir)
      END DO
    END DO
    CALL ZHPTRS(uplo, n, nrhs, ap, ipiv, btmp, ldb, info)
    IF (info /= 0) THEN
      RETURN
    END IF
    DO ir = 1, nrhs
      DO i = 1, n
        bdb(idir, i, ir) = btmp(i, ir)
      END DO
    END DO

    IF (uplo == 'L' .or. uplo == 'l') THEN
      DO j = 1, n
        DO i = j, n
          k = i + (j - 1)*(2*n - j)/2
          adb(idir, k) = (0.0d0, 0.0d0)
          DO ir = 1, nrhs
            adb(idir, k) = adb(idir, k) + btmp(i, ir)*DCONJG(b(j, ir)) + DCONJG(btmp(j, ir))*b(i, ir)
          END DO
          IF (i == j) THEN
            adb(idir, k) = -0.5d0*adb(idir, k)
          ELSE
            adb(idir, k) = -adb(idir, k)
          END IF
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = 1, j
          k = i + (j - 1)*j/2
          adb(idir, k) = (0.0d0, 0.0d0)
          DO ir = 1, nrhs
            adb(idir, k) = adb(idir, k) + btmp(i, ir)*DCONJG(b(j, ir)) + DCONJG(btmp(j, ir))*b(i, ir)
          END DO
          IF (i == j) THEN
            adb(idir, k) = -0.5d0*adb(idir, k)
          ELSE
            adb(idir, k) = -adb(idir, k)
          END IF
        END DO
      END DO
    END IF
  END DO

END SUBROUTINE ZHPSV_BV
