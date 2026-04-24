!  DGEEVX_DV: vector forward mode — restore A before each DGEEVX_D.
!
!  =====================================================================
SUBROUTINE DGEEVX_DV(balanc, jobvl, jobvr, sense, n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, iwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n, ndir
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  INTEGER :: iwork(*)
  DOUBLE PRECISION, INTENT(OUT) :: abnrm
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, n, lda)
  DOUBLE PRECISION, INTENT(OUT) :: wr(n), wrd(ndir, n), wi(n), wid(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, n), vld(ndir, ldvl, n)
  DOUBLE PRECISION, INTENT(OUT) :: vr(ldvr, n), vrd(ndir, ldvr, n)
  DOUBLE PRECISION, INTENT(OUT) :: scale(*), rconde(*), rcondv(*)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
  DOUBLE PRECISION, ALLOCATABLE :: a_base(:, :)
  EXTERNAL :: DGEEVX_D, DLACPY

  ALLOCATE(a_base(lda, n))
  CALL DLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL DLACPY('A', n, n, a_base, lda, a, lda)
    CALL DGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad(1, 1, 1), lda, wr, wrd(1, 1), wi, wid(1, 1), &
         vl, vld(1, 1, 1), ldvl, vr, vrd(1, 1, 1), ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(1, 1), lwork, iwork, info)
    DEALLOCATE(a_base)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL DLACPY('A', n, n, a_base, lda, a, lda)
    CALL DGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad(idir, 1, 1), lda, wr, wrd(idir, 1), wi, wid(idir, 1), &
         vl, vld(idir, 1, 1), ldvl, vr, vrd(idir, 1, 1), ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(idir, 1), lwork, iwork, info)
  END DO
  DEALLOCATE(a_base)

END SUBROUTINE DGEEVX_DV
