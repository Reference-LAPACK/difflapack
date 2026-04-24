!  SSPSV_D: Forward tangent for SSPSV (symmetric indefinite packed).
!
!  =====================================================================
SUBROUTINE SSPSV_D(uplo, n, nrhs, ap, dap, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  REAL, INTENT(INOUT) :: ap(*), b(ldb, *)
  REAL, INTENT(IN) :: dap(*)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: ir, info_rs

  EXTERNAL :: SSPSV, SSPTRS, SSPMV

  CALL SSPSV(uplo, n, nrhs, ap, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    CALL SSPMV(uplo, n, -1.0e0, dap, b(1, ir), 1, 1.0e0, bd(1, ir), 1)
  END DO
  CALL SSPTRS(uplo, n, nrhs, ap, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SSPSV_D
