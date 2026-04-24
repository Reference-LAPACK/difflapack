!  SSYSV_B: Reverse adjoint for SSYSV (symmetric A_bar full matrix, like SPOSV_B).
!
!  =====================================================================
SUBROUTINE SSYSV_B(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  REAL, INTENT(OUT) :: adb(lda, *)
  REAL, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k

  EXTERNAL :: SSYTRS

  info = 0

  CALL SSYTRS(uplo, n, nrhs, a, lda, ipiv, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = 0.0e0
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k)*b(j, k) + bdb(j, k)*b(i, k)
      END DO
      adb(i, j) = -0.5e0*adb(i, j)
    END DO
  END DO

END SUBROUTINE SSYSV_B
