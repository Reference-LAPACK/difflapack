!  DSYSV_B: Reverse adjoint for DSYSV (symmetric A_bar full matrix, like DPOSV_B).
!
!  =====================================================================
SUBROUTINE DSYSV_B(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k

  EXTERNAL :: DSYTRS

  info = 0

  CALL DSYTRS(uplo, n, nrhs, a, lda, ipiv, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = 0.0d0
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k)*b(j, k) + bdb(j, k)*b(i, k)
      END DO
      adb(i, j) = -0.5d0*adb(i, j)
    END DO
  END DO

END SUBROUTINE DSYSV_B
