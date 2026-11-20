!  DSPSV_B: Reverse adjoint for DSPSV; A_bar packed like AP.
!
!  =====================================================================
SUBROUTINE DSPSV_B(uplo, n, nrhs, ap, adb, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  DOUBLE PRECISION, INTENT(IN) :: ap(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(*)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ir

  EXTERNAL :: DSPTRS

  info = 0

  CALL DSPTRS(uplo, n, nrhs, ap, ipiv, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  IF (uplo == 'L' .or. uplo == 'l') THEN
    DO j = 1, n
      DO i = j, n
        k = i + (j - 1)*(2*n - j)/2
        adb(k) = 0.0d0
        DO ir = 1, nrhs
          adb(k) = adb(k) + bdb(i, ir)*b(j, ir) + bdb(j, ir)*b(i, ir)
        END DO
        IF (i == j) THEN
          adb(k) = -0.5d0*adb(k)
        ELSE
          adb(k) = -adb(k)
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, j
        k = i + (j - 1)*j/2
        adb(k) = 0.0d0
        DO ir = 1, nrhs
          adb(k) = adb(k) + bdb(i, ir)*b(j, ir) + bdb(j, ir)*b(i, ir)
        END DO
        IF (i == j) THEN
          adb(k) = -0.5d0*adb(k)
        ELSE
          adb(k) = -adb(k)
        END IF
      END DO
    END DO
  END IF

END SUBROUTINE DSPSV_B
