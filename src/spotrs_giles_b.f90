!  SPOTRS_B: Reverse for SPOTRS after primal SPD solve.
!
!  =====================================================================
SUBROUTINE SPOTRS_B(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  REAL, INTENT(OUT) :: adb(lda, *)
  REAL, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k

  EXTERNAL :: SPOTRS

  info = 0

  CALL SPOTRS(uplo, n, nrhs, a, lda, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = 0.0e0
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k)*b(j, k) + bdb(j, k)*b(i, k)
      END DO
      adb(i, j) = -0.5e0 * adb(i, j)
    END DO
  END DO

END SUBROUTINE SPOTRS_B
