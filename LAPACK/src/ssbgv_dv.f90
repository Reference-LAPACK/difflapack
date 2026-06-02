!  SSBGV_DV: vector forward mode — restore AB and BB before each SSBGV_D (primal destroys both).
!
!  =====================================================================
SUBROUTINE SSBGV_DV(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd,  work, workd, lwork, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd, ndir
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: ab(ldab, *), bb(ldbb, *)
  REAL, INTENT(INOUT) :: abd(ndir, ldab, n)
  REAL, INTENT(IN) :: bbd(ndir, ldbb, n)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
  REAL, ALLOCATABLE :: ab_base(:, :), bb_base(:, :)
  REAL :: wd_tmp(n)
  EXTERNAL :: SSBGV_D, SLACPY

  ALLOCATE(ab_base(ldab, n), bb_base(ldbb, n))
  CALL SLACPY('A', ldab, n, ab, ldab, ab_base, ldab)
  CALL SLACPY('A', ldbb, n, bb, ldbb, bb_base, ldbb)
  IF (lwork == -1) THEN
    CALL SLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL SLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL SSBGV_D(itype, jobz, uplo, n, kd, ab, abd(1, 1, 1), ldab, bb, bbd(1, 1, 1), ldbb, &
        w, wd_tmp, work, workd(1, 1), lwork, info)
    wd(1, 1:n) = wd_tmp(1:n)
    DEALLOCATE(ab_base, bb_base)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL SLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL SLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL SSBGV_D(itype, jobz, uplo, n, kd, ab, abd(idir, 1, 1), ldab, bb, bbd(idir, 1, 1), ldbb, &
        w, wd_tmp, work, workd(idir, 1), lwork, info)
    wd(idir, 1:n) = wd_tmp(1:n)
  END DO
  DEALLOCATE(ab_base, bb_base)

END SUBROUTINE SSBGV_DV
