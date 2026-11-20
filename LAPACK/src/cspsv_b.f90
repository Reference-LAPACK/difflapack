!  CSPSV_B: Reverse adjoint for CSPSV (complex symmetric packed A_bar).
!  A^{-H} cotangent via conj(CSPTRS(conj(·))) — see CSYSV_B.
!
!  =====================================================================
SUBROUTINE CSPSV_B(uplo, n, nrhs, ap, adb, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX, INTENT(IN) :: ap(*), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(*)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ir

  EXTERNAL :: CSPTRS

  info = 0

  DO j = 1, nrhs
    DO i = 1, n
      bdb(i, j) = CONJG(bdb(i, j))
    END DO
  END DO

  CALL CSPTRS(uplo, n, nrhs, ap, ipiv, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, nrhs
    DO i = 1, n
      bdb(i, j) = CONJG(bdb(i, j))
    END DO
  END DO

  IF (uplo == 'L' .or. uplo == 'l') THEN
    DO j = 1, n
      DO i = j, n
        k = i + (j - 1) * (2*n - j) / 2
        adb(k) = (0.0e0, 0.0e0)
        DO ir = 1, nrhs
          adb(k) = adb(k) + bdb(i, ir) * CONJG(b(j, ir)) + bdb(j, ir) * CONJG(b(i, ir))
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
        k = i + (j - 1) * j / 2
        adb(k) = (0.0e0, 0.0e0)
        DO ir = 1, nrhs
          adb(k) = adb(k) + bdb(i, ir) * CONJG(b(j, ir)) + bdb(j, ir) * CONJG(b(i, ir))
        END DO
        IF (i == j) THEN
          adb(k) = -0.5d0*adb(k)
        ELSE
          adb(k) = -adb(k)
        END IF
      END DO
    END DO
  END IF

END SUBROUTINE CSPSV_B
