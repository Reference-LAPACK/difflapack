!  SPPSV_D: Forward tangent for SPPSV (SPD packed, UPLO='L' or 'U').
!
!  dX = A^{-1}(dB - dA X) via SPPTRS after SPPSV; dA applied with SSPMV per RHS column.
!
!  =====================================================================
SUBROUTINE SPPSV_D(uplo, n, nrhs, ap, dap, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: ap(*), b(ldb, *)
  REAL, INTENT(IN) :: dap(*)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: ir, info_rs

  EXTERNAL :: SPPSV, SPPTRS, SSPMV

  CALL SPPSV(uplo, n, nrhs, ap, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    CALL SSPMV(uplo, n, -1.0e0, dap, b(1, ir), 1, 1.0e0, bd(1, ir), 1)
  END DO
  CALL SPPTRS(uplo, n, nrhs, ap, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SPPSV_D
