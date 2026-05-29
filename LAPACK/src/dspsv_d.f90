!  DSPSV_D: Forward tangent for DSPSV (symmetric indefinite packed).
!
!  =====================================================================
SUBROUTINE DSPSV_D(uplo, n, nrhs, ap, dap, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: dap(*)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: ir, info_rs

  EXTERNAL :: DSPSV, DSPTRS, DSPMV

  CALL DSPSV(uplo, n, nrhs, ap, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    CALL DSPMV(uplo, n, -1.0d0, dap, b(1, ir), 1, 1.0d0, bd(1, ir), 1)
  END DO
  CALL DSPTRS(uplo, n, nrhs, ap, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DSPSV_D
