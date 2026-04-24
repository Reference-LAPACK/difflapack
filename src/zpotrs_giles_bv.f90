!  ZPOTRS_BV: Vector reverse for ZPOTRS (HPD).
!
!  =====================================================================
SUBROUTINE ZPOTRS_BV(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(ndir, lda, n)
  COMPLEX*16, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  COMPLEX*16, PARAMETER :: half = (-0.5d0, 0.0d0)
  INTEGER :: i, j, k, idir
  COMPLEX*16, ALLOCATABLE :: btmp(:, :)

  EXTERNAL :: ZPOTRS

  info = 0

  DO idir = 1, ndir
    ! Solve per direction (dir-first slices are not contiguous).
    ALLOCATE(btmp(ldb, nrhs))
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL ZPOTRS(uplo, n, nrhs, a, lda, btmp, ldb, info)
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
        adb(idir, i, j) = (0.0d0, 0.0d0)
        DO k = 1, nrhs
          adb(idir, i, j) = adb(idir, i, j) + btmp(i, k)*DCONJG(b(j, k)) + DCONJG(btmp(j, k))*b(i, k)
        END DO
        adb(idir, i, j) = half * adb(idir, i, j)
      END DO
    END DO
    DEALLOCATE(btmp)
  END DO

END SUBROUTINE ZPOTRS_BV
