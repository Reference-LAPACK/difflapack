!  CGETRS_BV: Vector reverse for CGETRS (TRANS='N', 'T', or 'C'), fixed pivots.
!
!  =====================================================================
SUBROUTINE CGETRS_BV(trans, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0), czero = (0.0e0, 0.0e0)
  INTEGER :: idir, ii, jj, jd, info_rs, alloc_stat
  COMPLEX, ALLOCATABLE :: wrk(:, :)
  COMPLEX, ALLOCATABLE :: btmp(:, :), atmp(:, :)

  EXTERNAL :: CGETRS, CGEMM

  info = 0
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't' &
       .OR. trans == 'C' .OR. trans == 'c')) THEN
    info = -1
    RETURN
  END IF

  IF (trans == 'N' .OR. trans == 'n') THEN
    DO idir = 1, ndir
      ALLOCATE(btmp(ldb, nrhs), atmp(lda, n))
      DO jd = 1, nrhs
        DO ii = 1, n
          btmp(ii, jd) = bdb(idir, ii, jd)
        END DO
      END DO
      CALL CGETRS('C', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
      IF (info_rs /= 0) THEN
        info = info_rs
        DEALLOCATE(btmp, atmp)
        RETURN
      END IF
      DO jd = 1, nrhs
        DO ii = 1, n
          bdb(idir, ii, jd) = btmp(ii, jd)
        END DO
      END DO
      CALL CGEMM('N', 'C', n, n, nrhs, neg_one, btmp, ldb, b, ldb, czero, atmp, lda)
      DO jj = 1, n
        DO ii = 1, n
          adb(idir, ii, jj) = atmp(ii, jj)
        END DO
      END DO
      DEALLOCATE(btmp, atmp)
    END DO
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    ALLOCATE(wrk(n, n), stat=alloc_stat)
    IF (alloc_stat /= 0) THEN
      info = -100
      RETURN
    END IF
    DO idir = 1, ndir
      ALLOCATE(btmp(ldb, nrhs), atmp(lda, n))
      DO jd = 1, nrhs
        DO ii = 1, n
          btmp(ii, jd) = bdb(idir, ii, jd)
        END DO
      END DO
      CALL CGEMM('N', 'C', n, n, nrhs, one, b, ldb, btmp, ldb, czero, atmp, lda)
      DO jj = 1, n
        DO ii = 1, n
          adb(idir, ii, jj) = atmp(ii, jj)
        END DO
      END DO
      DO jj = 1, n
        DO ii = 1, n
          wrk(ii, jj) = adb(idir, jj, ii)
        END DO
      END DO
      CALL CGETRS('N', n, n, a, lda, ipiv, wrk, n, info_rs)
      IF (info_rs /= 0) THEN
        info = info_rs
        DEALLOCATE(wrk, btmp, atmp)
        RETURN
      END IF
      DO jj = 1, n
        DO ii = 1, n
          adb(idir, ii, jj) = -conjg(wrk(jj, ii))
        END DO
      END DO
      DO jd = 1, nrhs
        DO ii = 1, n
          btmp(ii, jd) = conjg(btmp(ii, jd))
        END DO
      END DO
      CALL CGETRS('N', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
      IF (info_rs /= 0) THEN
        info = info_rs
        DEALLOCATE(wrk, btmp, atmp)
        RETURN
      END IF
      DO jd = 1, nrhs
        DO ii = 1, n
          bdb(idir, ii, jd) = conjg(btmp(ii, jd))
        END DO
      END DO
      DEALLOCATE(btmp, atmp)
    END DO
    DEALLOCATE(wrk)
  ELSE
    DO idir = 1, ndir
      ALLOCATE(btmp(ldb, nrhs), atmp(lda, n))
      DO jd = 1, nrhs
        DO ii = 1, n
          btmp(ii, jd) = bdb(idir, ii, jd)
        END DO
      END DO
      CALL CGETRS('N', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
      IF (info_rs /= 0) THEN
        info = info_rs
        DEALLOCATE(btmp, atmp)
        RETURN
      END IF
      DO jd = 1, nrhs
        DO ii = 1, n
          bdb(idir, ii, jd) = btmp(ii, jd)
        END DO
      END DO
      CALL CGEMM('N', 'C', n, n, nrhs, neg_one, b, ldb, btmp, ldb, czero, atmp, lda)
      DO jj = 1, n
        DO ii = 1, n
          adb(idir, ii, jj) = atmp(ii, jj)
        END DO
      END DO
      DEALLOCATE(btmp, atmp)
    END DO
  END IF

END SUBROUTINE CGETRS_BV
