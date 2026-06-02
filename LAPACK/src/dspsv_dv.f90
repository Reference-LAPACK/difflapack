!  DSPSV_DV: Vector forward for DSPSV (packed symmetric indefinite).
!
!  =====================================================================
SUBROUTINE DSPSV_DV(uplo, n, npack, nrhs, ap, dap, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, npack, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: dap(ndir, npack)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, ir, info_rs, i, j, k
  DOUBLE PRECISION :: btmp(ldb, nrhs), dap1(npack)

  EXTERNAL :: DSPSV, DSPTRS, DSPMV

  CALL DSPSV(uplo, n, nrhs, ap, ipiv, b, ldb, info)
  IF (info /= 0) RETURN

  DO idir = 1, ndir
    DO j = 1, nrhs
      DO i = 1, n
        btmp(i, j) = bd(idir, i, j)
      END DO
    END DO
    DO k = 1, npack
      dap1(k) = dap(idir, k)
    END DO
    DO ir = 1, nrhs
      CALL DSPMV(uplo, n, -1.0d0, dap1, b(1, ir), 1, 1.0d0, btmp(1, ir), 1)
    END DO
    CALL DSPTRS(uplo, n, nrhs, ap, ipiv, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bd(idir, i, j) = btmp(i, j)
      END DO
    END DO
  END DO

END SUBROUTINE DSPSV_DV
