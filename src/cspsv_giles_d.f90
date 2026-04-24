!  CSPSV_D: Forward tangent for CSPSV (complex symmetric indefinite packed).
!
!  =====================================================================
SUBROUTINE CSPSV_D(uplo, n, nrhs, ap, dap, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX, INTENT(INOUT) :: ap(*), b(ldb, *)
  COMPLEX, INTENT(IN) :: dap(*)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: ir, info_rs

  EXTERNAL :: CSPSV, CSPTRS, CSPMV

  CALL CSPSV(uplo, n, nrhs, ap, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    CALL CSPMV(uplo, n, neg_one, dap, b(1, ir), 1, one, bd(1, ir), 1)
  END DO
  CALL CSPTRS(uplo, n, nrhs, ap, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CSPSV_D
