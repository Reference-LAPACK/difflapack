!  DTRTRS_BV: Vector reverse for DTRTRS (DIAG='N' or 'U'; TRANS='N' or 'T').
!
!  =====================================================================
SUBROUTINE DTRTRS_BV(uplo, trans, diag, n, nrhs, a, adb, lda, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: idir, info_rs, i, j
  DOUBLE PRECISION, ALLOCATABLE :: btmp(:, :), atmp(:, :)

  EXTERNAL :: DTRTRS, DGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't')) THEN
    info = -1
    RETURN
  END IF

  DO idir = 1, ndir
    ! Solve per direction (dir-first slices are not contiguous).
    ALLOCATE(btmp(ldb, nrhs), atmp(lda, n))
    DO j = 1, nrhs
      DO i = 1, n
        btmp(i, j) = bdb(idir, i, j)
      END DO
    END DO
    IF (trans == 'N' .OR. trans == 'n') THEN
      CALL DTRTRS(uplo, 'T', diag, n, nrhs, a, lda, btmp, ldb, info_rs)
    ELSE
      CALL DTRTRS(uplo, 'N', diag, n, nrhs, a, lda, btmp, ldb, info_rs)
    END IF
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(btmp, atmp)
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bdb(idir, i, j) = btmp(i, j)
      END DO
    END DO
    IF (trans == 'N' .OR. trans == 'n') THEN
      CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, btmp, ldb, b, ldb, 0.0d0, atmp, lda)
    ELSE
      CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, b, ldb, btmp, ldb, 0.0d0, atmp, lda)
    END IF
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = atmp(i, j)
      END DO
    END DO
    IF (diag == 'U' .OR. diag == 'u') THEN
      DO i = 1, n
        adb(idir, i, i) = 0.0d0
      END DO
    END IF
    DEALLOCATE(btmp, atmp)
  END DO

END SUBROUTINE DTRTRS_BV
