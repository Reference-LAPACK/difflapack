!  SSPSV_DV: Vector forward for SSPSV (packed symmetric indefinite).
!
!  =====================================================================
SUBROUTINE SSPSV_DV(uplo, n, npack, nrhs, ap, dap, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, npack, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  REAL, INTENT(INOUT) :: ap(*), b(ldb, *)
  REAL, INTENT(IN) :: dap(ndir, npack)
  REAL, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, ir, info_rs, i, j, k
  REAL :: btmp(ldb, nrhs), dap1(npack)

  EXTERNAL :: SSPSV, SSPTRS, SSPMV

  CALL SSPSV(uplo, n, nrhs, ap, ipiv, b, ldb, info)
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
      CALL SSPMV(uplo, n, -1.0e0, dap1, b(1, ir), 1, 1.0e0, btmp(1, ir), 1)
    END DO
    CALL SSPTRS(uplo, n, nrhs, ap, ipiv, btmp, ldb, info_rs)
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

END SUBROUTINE SSPSV_DV
