!  DPPSV_D: Forward tangent for DPPSV (SPD packed, UPLO='L' or 'U').
!
!  dX = A^{-1}(dB - dA X) via DPPTRS after DPPSV; dA applied with DSPMV per RHS column.
!
!  =====================================================================
SUBROUTINE DPPSV_D(uplo, n, nrhs, ap, dap, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: dap(*)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: ir, info_rs

  EXTERNAL :: DPPSV, DPPTRS, DSPMV

  CALL DPPSV(uplo, n, nrhs, ap, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    CALL DSPMV(uplo, n, -1.0d0, dap, b(1, ir), 1, 1.0d0, bd(1, ir), 1)
  END DO
  CALL DPPTRS(uplo, n, nrhs, ap, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DPPSV_D
