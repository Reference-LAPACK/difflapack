!  DSBGV_DV: vector forward mode — restore AB and BB before each DSBGV_D (primal destroys both).
!
!  =====================================================================
SUBROUTINE DSBGV_DV(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd,  work, workd, lwork, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd, ndir
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *), bb(ldbb, *)
  DOUBLE PRECISION, INTENT(INOUT) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(IN) :: bbd(ndir, ldbb, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
  DOUBLE PRECISION, ALLOCATABLE :: ab_base(:, :), bb_base(:, :)
  EXTERNAL :: DSBGV_D, DLACPY

  ALLOCATE(ab_base(ldab, n), bb_base(ldbb, n))
  CALL DLACPY('A', ldab, n, ab, ldab, ab_base, ldab)
  CALL DLACPY('A', ldbb, n, bb, ldbb, bb_base, ldbb)
  IF (lwork == -1) THEN
    CALL DLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL DLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL DSBGV_D(itype, jobz, uplo, n, kd, ab, abd(1, 1, 1), ldab, bb, bbd(1, 1, 1), ldbb, &
        w, wd(1, 1), work, workd(1, 1), lwork, info)
    DEALLOCATE(ab_base, bb_base)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL DLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL DLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL DSBGV_D(itype, jobz, uplo, n, kd, ab, abd(idir, 1, 1), ldab, bb, bbd(idir, 1, 1), ldbb, &
        w, wd(idir, 1), work, workd(idir, 1), lwork, info)
  END DO
  DEALLOCATE(ab_base, bb_base)

END SUBROUTINE DSBGV_DV
