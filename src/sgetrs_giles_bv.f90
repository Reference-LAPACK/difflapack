!  SGETRS_BV: Vector reverse for SGETRS (TRANS='N' or 'T'), fixed pivots.
!
!  =====================================================================
SUBROUTINE SGETRS_BV(trans, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(OUT) :: adb(ndir, lda, n)
  REAL, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: idir, info_rs, i, j
  REAL, ALLOCATABLE :: btmp(:, :), atmp(:, :)

  EXTERNAL :: SGETRS, SGEMM

  info = 0
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't')) THEN
    info = -1
    RETURN
  END IF

  DO idir = 1, ndir
    ! Solve per direction (dir-first slices are not contiguous).
    ALLOCATE(btmp(ldb, nrhs))
    DO j = 1, nrhs
      DO i = 1, n
        btmp(i, j) = bdb(idir, i, j)
      END DO
    END DO
    IF (trans == 'N' .OR. trans == 'n') THEN
      CALL SGETRS('T', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
    ELSE
      CALL SGETRS('N', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
    END IF
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(btmp)
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bdb(idir, i, j) = btmp(i, j)
      END DO
    END DO
    ALLOCATE(atmp(lda, n))
    IF (trans == 'N' .OR. trans == 'n') THEN
      CALL SGEMM('N', 'T', n, n, nrhs, -1.0e0, btmp, ldb, b, ldb, 0.0e0, atmp, lda)
    ELSE
      CALL SGEMM('N', 'T', n, n, nrhs, -1.0e0, b, ldb, btmp, ldb, 0.0e0, atmp, lda)
    END IF
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = atmp(i, j)
      END DO
    END DO
    DEALLOCATE(btmp)
    DEALLOCATE(atmp)
  END DO

END SUBROUTINE SGETRS_BV
