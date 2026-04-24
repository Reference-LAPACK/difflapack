!  CGESDD_BV: Vector reverse for CGESDD (JOBZ='S'); NDIR independent cotangents.
!
!  Allocates per-direction WORK/RWORK/IWORK to avoid LAPACK scratch carryover.
!
!  =====================================================================
SUBROUTINE CGESDD_BV(jobz, m, n, lda, lds, a, adb, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, lds, ldu, ldvt, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  COMPLEX, INTENT(IN) :: a(lda, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  REAL, INTENT(OUT) :: s(lds)
  REAL, INTENT(IN) :: sbar(ndir, lds)
  COMPLEX, INTENT(OUT) :: u(ldu, lds), vt(ldvt, n)
  COMPLEX, INTENT(IN) :: ubar(ndir, ldu, lds), vtbar(ndir, ldvt, n)
  COMPLEX, INTENT(INOUT) :: work(*)
  REAL, INTENT(INOUT) :: rwork(*)

  INTEGER :: idir, info_b, lwopt, info_sv, liw, i, j
  COMPLEX, ALLOCATABLE :: loc_work(:), acopy(:, :), adb_dir(:, :)
  COMPLEX, ALLOCATABLE :: ubar_dir(:, :), vtbar_dir(:, :)
  REAL, ALLOCATABLE :: loc_rwork(:), sbar_dir(:)
  INTEGER, ALLOCATABLE :: loc_iwork(:)
  LOGICAL :: lsame

  EXTERNAL :: CGESDD_GILES_REV1, CGESDD, CLACPY, LSAME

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

  ! Workspace query: CGESDD overwrites A.
  ALLOCATE(acopy(lda, n))
  CALL CLACPY('A', m, n, a, lda, acopy, lda)
  CALL CGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info_sv)
  DEALLOCATE(acopy)
  IF (info_sv /= 0) THEN
    info = info_sv
    RETURN
  END IF
  lwopt = INT(REAL(work(1)))
  IF (lwork < lwopt) THEN
    info = -3
    work(1) = CMPLX(REAL(lwopt), 0.0e0)
    RETURN
  END IF

  DO idir = 1, ndir
    ALLOCATE(loc_work(lwork))
    ALLOCATE(loc_rwork(5 * lda * lda + 5 * lda + 128))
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

    CALL CGESDD_GILES_REV1(jobz, m, n, a, adb_dir, lda, s, sbar_dir, u, ubar_dir, ldu, vt, vtbar_dir, ldvt, loc_work, lwork, &
         loc_rwork, loc_iwork, info_b)
    adb(idir, :, :) = adb_dir(:, :)
    DEALLOCATE(adb_dir)
    DEALLOCATE(sbar_dir, ubar_dir, vtbar_dir)
    DEALLOCATE(loc_work)
    DEALLOCATE(loc_rwork)
    DEALLOCATE(loc_iwork)
    IF (info_b /= 0) THEN
      info = info_b
      RETURN
    END IF
  END DO

END SUBROUTINE CGESDD_BV

