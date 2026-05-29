!  ZPOTRS_B: Reverse for ZPOTRS after primal HPD solve (Hermitian A_bar).
!
!  =====================================================================
SUBROUTINE ZPOTRS_B(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(lda, *)
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  COMPLEX*16, PARAMETER :: half = (-0.5d0, 0.0d0)
  INTEGER :: i, j, k

  EXTERNAL :: ZPOTRS

  info = 0

  CALL ZPOTRS(uplo, n, nrhs, a, lda, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = (0.0d0, 0.0d0)
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k)*DCONJG(b(j, k)) + DCONJG(bdb(j, k))*b(i, k)
      END DO
      adb(i, j) = half * adb(i, j)
    END DO
  END DO

END SUBROUTINE ZPOTRS_B
