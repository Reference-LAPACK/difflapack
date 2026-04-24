!  CPOSV_BV: Vector reverse for CPOSV — per-direction CPOTRS, then Hermitian A_bar.
!
!  =====================================================================
SUBROUTINE CPOSV_BV(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir
  COMPLEX :: btmp(ldb, nrhs)

  EXTERNAL :: CPOTRS

  info = 0

  DO idir = 1, ndir
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL CPOTRS(uplo, n, nrhs, a, lda, btmp, ldb, info)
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
        adb(idir, i, j) = (0.0e0, 0.0e0)
        DO k = 1, nrhs
          adb(idir, i, j) = adb(idir, i, j) + btmp(i, k)*CONJG(b(j, k)) + CONJG(btmp(j, k))*b(i, k)
        END DO
        adb(idir, i, j) = -0.5e0*adb(idir, i, j)
      END DO
    END DO
  END DO

END SUBROUTINE CPOSV_BV
