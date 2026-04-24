!  ZTRTRS_BV: Vector reverse for ZTRTRS (DIAG='N' or 'U'; TRANS='N', 'T', or 'C').
!
!  =====================================================================
SUBROUTINE ZTRTRS_BV(uplo, trans, diag, n, nrhs, a, adb, lda, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  DOUBLE COMPLEX, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0), czero = (0.0d0, 0.0d0)
  INTEGER :: idir, ii, jj, jd, info_rs, alloc_stat
  DOUBLE COMPLEX, ALLOCATABLE :: wrk(:, :)
  DOUBLE COMPLEX, ALLOCATABLE :: btmp(:, :), atmp(:, :)

  EXTERNAL :: ZTRTRS, ZGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF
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
      CALL ZTRTRS(uplo, 'C', diag, n, nrhs, a, lda, btmp, ldb, info_rs)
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
      CALL ZGEMM('N', 'C', n, n, nrhs, neg_one, btmp, ldb, b, ldb, czero, atmp, lda)
      DO jj = 1, n
        DO ii = 1, n
          adb(idir, ii, jj) = atmp(ii, jj)
        END DO
      END DO
      IF (diag == 'U' .OR. diag == 'u') THEN
        DO ii = 1, n
          adb(idir, ii, ii) = czero
        END DO
      END IF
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
      CALL ZGEMM('N', 'C', n, n, nrhs, one, b, ldb, btmp, ldb, czero, atmp, lda)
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
      CALL ZTRTRS(uplo, 'N', diag, n, n, a, lda, wrk, n, info_rs)
      IF (info_rs /= 0) THEN
        info = info_rs
        DEALLOCATE(wrk, btmp, atmp)
        RETURN
      END IF
      DO jj = 1, n
        DO ii = 1, n
          adb(idir, ii, jj) = -dconjg(wrk(jj, ii))
        END DO
      END DO
      DO jd = 1, nrhs
        DO ii = 1, n
          btmp(ii, jd) = dconjg(btmp(ii, jd))
        END DO
      END DO
      CALL ZTRTRS(uplo, 'N', diag, n, nrhs, a, lda, btmp, ldb, info_rs)
      IF (info_rs /= 0) THEN
        info = info_rs
        DEALLOCATE(wrk, btmp, atmp)
        RETURN
      END IF
      DO jd = 1, nrhs
        DO ii = 1, n
          bdb(idir, ii, jd) = dconjg(btmp(ii, jd))
        END DO
      END DO
      IF (diag == 'U' .OR. diag == 'u') THEN
        DO ii = 1, n
          adb(idir, ii, ii) = czero
        END DO
      END IF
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
      CALL ZTRTRS(uplo, 'N', diag, n, nrhs, a, lda, btmp, ldb, info_rs)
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
      CALL ZGEMM('N', 'C', n, n, nrhs, neg_one, b, ldb, btmp, ldb, czero, atmp, lda)
      DO jj = 1, n
        DO ii = 1, n
          adb(idir, ii, jj) = atmp(ii, jj)
        END DO
      END DO
      IF (diag == 'U' .OR. diag == 'u') THEN
        DO ii = 1, n
          adb(idir, ii, ii) = czero
        END DO
      END IF
      DEALLOCATE(btmp, atmp)
    END DO
  END IF

END SUBROUTINE ZTRTRS_BV
