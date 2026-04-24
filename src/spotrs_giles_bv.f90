!  SPOTRS_BV: Vector reverse for SPOTRS (SPD).
!
!  =====================================================================
SUBROUTINE SPOTRS_BV(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(OUT) :: adb(ndir, lda, n)
  REAL, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir
  REAL, ALLOCATABLE :: btmp(:, :)

  EXTERNAL :: SPOTRS

  info = 0

  DO idir = 1, ndir
    ! Solve per direction (dir-first slices are not contiguous).
    ALLOCATE(btmp(ldb, nrhs))
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL SPOTRS(uplo, n, nrhs, a, lda, btmp, ldb, info)
    IF (info /= 0) THEN
      DEALLOCATE(btmp)
      RETURN
    END IF
    DO k = 1, nrhs
      DO i = 1, n
        bdb(idir, i, k) = btmp(i, k)
      END DO
    END DO
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = 0.0e0
        DO k = 1, nrhs
          adb(idir, i, j) = adb(idir, i, j) + btmp(i, k)*b(j, k) + btmp(j, k)*b(i, k)
        END DO
        adb(idir, i, j) = -0.5e0 * adb(idir, i, j)
      END DO
    END DO
    DEALLOCATE(btmp)
  END DO

END SUBROUTINE SPOTRS_BV
