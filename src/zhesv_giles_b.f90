!  ZHESV_B: Reverse adjoint for ZHESV (Hermitian A_bar full matrix).
!
!  =====================================================================
SUBROUTINE ZHESV_B(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(lda, *)
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k

  EXTERNAL :: ZHETRS

  info = 0

  CALL ZHETRS(uplo, n, nrhs, a, lda, ipiv, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = (0.0d0, 0.0d0)
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k)*DCONJG(b(j, k)) + DCONJG(bdb(j, k))*b(i, k)
      END DO
      adb(i, j) = -0.5d0*adb(i, j)
    END DO
  END DO

END SUBROUTINE ZHESV_B
