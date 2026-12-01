!  ZPBSV_B: Reverse adjoint for ZPBSV (Hermitian band).
!
!  =====================================================================
SUBROUTINE ZPBSV_B(uplo, n, kd, nrhs, ab, adb, ldab, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, kd, nrhs, ldab, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: ab(ldab, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(ldab, *)
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ilo, ihi, kr, info_rs
  LOGICAL :: lower

  EXTERNAL :: ZPBTRS

  info = 0
  lower = uplo == 'L' .or. uplo == 'l'

  CALL ZPBTRS(uplo, n, kd, nrhs, ab, ldab, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  adb(1:ldab, 1:n) = (0.0d0, 0.0d0)
  IF (lower) THEN
    DO j = 1, n
      ihi = min(n, j + kd)
      DO i = j, ihi
        kr = 1 + i - j
        DO k = 1, nrhs
          adb(kr, j) = adb(kr, j) + bdb(i, k)*CONJG(b(j, k)) + CONJG(bdb(j, k))*b(i, k)
        END DO
        IF (i == j) THEN
          adb(kr, j) = -0.5d0 * adb(kr, j)
        ELSE
          adb(kr, j) = -adb(kr, j)
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      ilo = max(1, j - kd)
      DO i = ilo, j
        kr = kd + 1 + i - j
        DO k = 1, nrhs
          adb(kr, j) = adb(kr, j) + bdb(i, k)*CONJG(b(j, k)) + CONJG(bdb(j, k))*b(i, k)
        END DO
        IF (i == j) THEN
          adb(kr, j) = -0.5d0 * adb(kr, j)
        ELSE
          adb(kr, j) = -adb(kr, j)
        END IF
      END DO
    END DO
  END IF

END SUBROUTINE ZPBSV_B
