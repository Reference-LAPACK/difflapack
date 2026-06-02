!  ZSYSV_BV: Vector reverse for ZSYSV — per-direction ZSYTRS, then symmetric A_bar.
!
!  =====================================================================
SUBROUTINE ZSYSV_BV(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(ndir, lda, n)
  COMPLEX*16, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir
  COMPLEX*16 :: btmp(ldb, nrhs)

  EXTERNAL :: ZSYTRS

  info = 0

  DO idir = 1, ndir
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL ZSYTRS(uplo, n, nrhs, a, lda, ipiv, btmp, ldb, info)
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
        adb(idir, i, j) = (0.0d0, 0.0d0)
        DO k = 1, nrhs
          adb(idir, i, j) = adb(idir, i, j) + btmp(i, k)*b(j, k) + btmp(j, k)*b(i, k)
        END DO
        adb(idir, i, j) = -0.5d0*adb(idir, i, j)
      END DO
    END DO
  END DO

END SUBROUTINE ZSYSV_BV
