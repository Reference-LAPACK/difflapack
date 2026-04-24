!  SGESDD_BV: Vector reverse for SGESDD (JOBZ='S'); NDIR independent cotangents.
!
!  LDS >= min(M,N).  IWORK must have dimension at least 8*min(M,N).
!  Workspace query uses caller WORK/IWORK; each direction calls SGESDD_GILES_REV1
!  (shared with SGESDD_B; *_giles_bv does not call *_B) with fresh local scratch.
!
!  =====================================================================
SUBROUTINE SGESDD_BV(jobz, m, n, lda, lds, a, adb, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, iwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, lds, ldu, ldvt, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  REAL, INTENT(IN) :: a(lda, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(OUT) :: adb(ndir, lda, n)
  REAL, INTENT(OUT) :: s(lds)
  REAL, INTENT(IN) :: sbar(ndir, lds)
  REAL, INTENT(OUT) :: u(ldu, lds), vt(ldvt, n)
  REAL, INTENT(IN) :: ubar(ndir, ldu, lds), vtbar(ndir, ldvt, n)
  REAL, INTENT(INOUT) :: work(*)

  INTEGER :: idir, info_b, lwopt, info_sv, liw, i, j
  REAL, ALLOCATABLE :: loc_work(:), acopy(:, :), adb_dir(:, :)
  REAL, ALLOCATABLE :: sbar_dir(:), ubar_dir(:, :), vtbar_dir(:, :)
  INTEGER, ALLOCATABLE :: loc_iwork(:)
  LOGICAL :: lsame

  EXTERNAL :: SGESDD_GILES_REV1, SGESDD, SLACPY, LSAME

  info = 0
  IF (ndir < 1) THEN
    info = -5
    RETURN
  END IF
  IF (lds < min(m, n)) THEN
    info = -6
    RETURN
  END IF
  IF (m < 0 .OR. n < 0) THEN
    info = -4
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'S')) THEN
    info = -2
    RETURN
  END IF

  liw = 8 * min(m, n)

  ALLOCATE(acopy(lda, n))
  CALL SLACPY('A', m, n, a, lda, acopy, lda)
  CALL SGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, iwork, info_sv)
  DEALLOCATE(acopy)
  IF (info_sv /= 0) THEN
    info = info_sv
    RETURN
  END IF
  lwopt = INT(work(1))
  IF (lwork < lwopt) THEN
    info = -3
    work(1) = REAL(lwopt)
    RETURN
  END IF

  DO idir = 1, ndir
    ALLOCATE(loc_work(lwork))
    ALLOCATE(loc_iwork(liw))
    ALLOCATE(adb_dir(lda, n))
    ALLOCATE(sbar_dir(lds), ubar_dir(ldu, lds), vtbar_dir(ldvt, n))

    DO i = 1, lds
      sbar_dir(i) = sbar(idir, i)
    END DO
    DO j = 1, lds
      DO i = 1, m
        ubar_dir(i, j) = ubar(idir, i, j)
      END DO
    END DO
    DO j = 1, n
      DO i = 1, lds
        vtbar_dir(i, j) = vtbar(idir, i, j)
      END DO
    END DO

    CALL SGESDD_GILES_REV1(jobz, m, n, a, adb_dir, lda, s, sbar_dir, u, ubar_dir, ldu, vt, vtbar_dir, ldvt, loc_work, lwork, &
         loc_iwork, info_b)
    adb(idir, :, :) = adb_dir(:, :)
    DEALLOCATE(adb_dir)
    DEALLOCATE(sbar_dir, ubar_dir, vtbar_dir)
    DEALLOCATE(loc_work)
    DEALLOCATE(loc_iwork)
    IF (info_b /= 0) THEN
      info = info_b
      RETURN
    END IF
  END DO

END SUBROUTINE SGESDD_BV
