!  DGESVD_BV: Vector reverse for DGESVD (JOBU=JOBVT='S'); NDIR independent cotangents.
!
!  LDS >= min(M,N): leading dimension of SBAR rows.
!  Workspace query uses caller WORK; each direction calls DGESVD_GILES_REV1 (shared
!  with DGESVD_B; *_giles_bv does not call *_B) with fresh local scratch.
!
!  =====================================================================
SUBROUTINE DGESVD_BV(jobu, jobvt, m, n, lda, lds, a, adb, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobu, jobvt
  INTEGER, INTENT(IN) :: m, n, lda, lds, ldu, ldvt, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE PRECISION, INTENT(OUT) :: s(lds)
  DOUBLE PRECISION, INTENT(IN) :: sbar(ndir, lds)
  DOUBLE PRECISION, INTENT(OUT) :: u(ldu, lds), vt(ldvt, n)
  DOUBLE PRECISION, INTENT(IN) :: ubar(ndir, ldu, lds), vtbar(ndir, ldvt, n)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)

  INTEGER :: idir, info_b, lwopt, info_sv, i, j
  DOUBLE PRECISION, ALLOCATABLE :: loc_work(:), acopy(:, :), adb_dir(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: sbar_dir(:), ubar_dir(:, :), vtbar_dir(:, :)
  LOGICAL :: lsame

  EXTERNAL :: DGESVD_GILES_REV1, DGESVD, DLACPY, LSAME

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
  IF (.NOT. (LSAME(jobu, 'S') .AND. LSAME(jobvt, 'S'))) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(acopy(lda, n))
  CALL DLACPY('A', m, n, a, lda, acopy, lda)
  CALL DGESVD(jobu, jobvt, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, info_sv)
  DEALLOCATE(acopy)
  IF (info_sv /= 0) THEN
    info = info_sv
    RETURN
  END IF
  lwopt = INT(work(1))
  IF (lwork < lwopt) THEN
    info = -3
    work(1) = DBLE(lwopt)
    RETURN
  END IF

  DO idir = 1, ndir
    ALLOCATE(loc_work(lwork))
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

    CALL DGESVD_GILES_REV1(jobu, jobvt, m, n, a, adb_dir, lda, s, sbar_dir, u, ubar_dir, ldu, vt, vtbar_dir, ldvt, &
         loc_work, lwork, info_b)
    adb(idir, :, :) = adb_dir(:, :)
    DEALLOCATE(sbar_dir, ubar_dir, vtbar_dir)
    DEALLOCATE(adb_dir)
    DEALLOCATE(loc_work)
    IF (info_b /= 0) THEN
      info = info_b
      RETURN
    END IF
  END DO

END SUBROUTINE DGESVD_BV
