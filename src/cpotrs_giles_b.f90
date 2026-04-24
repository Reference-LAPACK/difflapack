!  CPOTRS_B: Reverse for CPOTRS after primal HPD solve (Hermitian A_bar).
!
!  =====================================================================
SUBROUTINE CPOTRS_B(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(lda, *)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  COMPLEX, PARAMETER :: half = (-0.5e0, 0.0e0)
  INTEGER :: i, j, k

  EXTERNAL :: CPOTRS

  info = 0

  CALL CPOTRS(uplo, n, nrhs, a, lda, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = (0.0e0, 0.0e0)
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k)*CONJG(b(j, k)) + CONJG(bdb(j, k))*b(i, k)
      END DO
      adb(i, j) = half * adb(i, j)
    END DO
  END DO

END SUBROUTINE CPOTRS_B
