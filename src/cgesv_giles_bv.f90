!  CGESV_BV: Vector reverse for CGESV.
!
!  =====================================================================
SUBROUTINE CGESV_BV(n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), czero = (0.0e0, 0.0e0)
  INTEGER :: idir, info_rs, i, j
  COMPLEX, ALLOCATABLE :: btmp(:, :), atmp(:, :)

  EXTERNAL :: CGETRS, CGEMM

  info = 0

  DO idir = 1, ndir
    ALLOCATE(btmp(ldb, nrhs), atmp(lda, n))
    DO j = 1, nrhs
      DO i = 1, n
        btmp(i, j) = bdb(idir, i, j)
      END DO
    END DO
    CALL CGETRS('C', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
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

    CALL CGEMM('N', 'C', n, n, nrhs, neg_one, btmp, ldb, b, ldb, czero, atmp, lda)
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = atmp(i, j)
      END DO
    END DO
    DEALLOCATE(btmp, atmp)
  END DO

END SUBROUTINE CGESV_BV
