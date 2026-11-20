!  DPBSV_B: Reverse adjoint after DPBTRF + DPBTRS (same as DPBSV).
!
!  B holds X; BDB holds X_bar on entry, B_bar on exit.  Symmetric band cotangent
!  (same algebra as DPOSV_B, restricted to stored triangle):
!    A_bar(i,j) = -1/2 * sum_k ( B_bar(i,k) X(j,k) + B_bar(j,k) X(i,k) )
!  written at each band storage location.
!
!  =====================================================================
SUBROUTINE DPBSV_B(uplo, n, kd, nrhs, ab, adb, ldab, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, kd, nrhs, ldab, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: ab(ldab, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(ldab, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ilo, ihi, kr, info_rs
  LOGICAL :: lower

  EXTERNAL :: DPBTRS

  info = 0
  lower = uplo == 'L' .or. uplo == 'l'

  CALL DPBTRS(uplo, n, kd, nrhs, ab, ldab, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  adb(1:ldab, 1:n) = 0.0d0
  IF (lower) THEN
    DO j = 1, n
      ihi = min(n, j + kd)
      DO i = j, ihi
        kr = 1 + i - j
        DO k = 1, nrhs
          adb(kr, j) = adb(kr, j) + bdb(i, k)*b(j, k) + bdb(j, k)*b(i, k)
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
          adb(kr, j) = adb(kr, j) + bdb(i, k)*b(j, k) + bdb(j, k)*b(i, k)
        END DO
        IF (i == j) THEN
          adb(kr, j) = -0.5d0 * adb(kr, j)
        ELSE
          adb(kr, j) = -adb(kr, j)
        END IF
      END DO
    END DO
  END IF

END SUBROUTINE DPBSV_B
