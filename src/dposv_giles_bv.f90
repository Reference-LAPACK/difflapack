!  DPOSV_BV: Vector reverse for DPOSV — per-direction DPOTRS, then SPD A_bar.
!
!  =====================================================================
SUBROUTINE DPOSV_BV(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir
  DOUBLE PRECISION :: btmp(ldb, nrhs)

  EXTERNAL :: DPOTRS

  info = 0

  DO idir = 1, ndir
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL DPOTRS(uplo, n, nrhs, a, lda, btmp, ldb, info)
    IF (info /= 0) THEN
      RETURN
    END IF
    DO k = 1, nrhs
      DO i = 1, n
        bdb(idir, i, k) = btmp(i, k)
      END DO
    END DO
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = 0.0d0
        DO k = 1, nrhs
          adb(idir, i, j) = adb(idir, i, j) + btmp(i, k)*b(j, k) + btmp(j, k)*b(i, k)
        END DO
        adb(idir, i, j) = -0.5d0*adb(idir, i, j)
      END DO
    END DO
  END DO

END SUBROUTINE DPOSV_BV
