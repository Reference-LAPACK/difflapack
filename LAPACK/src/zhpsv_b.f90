!  ZHPSV_B: Reverse adjoint for ZHPSV (Hermitian packed A_bar).
!
!  =====================================================================
SUBROUTINE ZHPSV_B(uplo, n, nrhs, ap, adb, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX*16, INTENT(IN) :: ap(*), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(*)
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ir

  EXTERNAL :: ZHPTRS

  info = 0

  CALL ZHPTRS(uplo, n, nrhs, ap, ipiv, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  IF (uplo == 'L' .or. uplo == 'l') THEN
    DO j = 1, n
      DO i = j, n
        k = i + (j - 1)*(2*n - j)/2
        adb(k) = (0.0d0, 0.0d0)
        DO ir = 1, nrhs
          adb(k) = adb(k) + bdb(i, ir)*DCONJG(b(j, ir)) + DCONJG(bdb(j, ir))*b(i, ir)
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
        adb(k) = (0.0d0, 0.0d0)
        DO ir = 1, nrhs
          adb(k) = adb(k) + bdb(i, ir)*DCONJG(b(j, ir)) + DCONJG(bdb(j, ir))*b(i, ir)
        END DO
        IF (i == j) THEN
          adb(k) = -0.5d0*adb(k)
        ELSE
          adb(k) = -adb(k)
        END IF
      END DO
    END DO
  END IF

END SUBROUTINE ZHPSV_B
