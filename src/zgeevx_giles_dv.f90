!  ZGEEVX_DV: vector forward mode — restore A before each ZGEEVX_D.
!
!  =====================================================================
SUBROUTINE ZGEEVX_DV(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n, ndir
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  DOUBLE PRECISION, INTENT(OUT) :: abnrm
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(ndir, n, lda)
  COMPLEX*16, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, n), vld(ndir, ldvl, n)
  COMPLEX*16, INTENT(OUT) :: vr(ldvr, n), vrd(ndir, ldvr, n)
  DOUBLE PRECISION, INTENT(OUT) :: scale(*), rconde(*), rcondv(*)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(MAX(1, LWORK), ndir)

  INTEGER :: idir
  COMPLEX*16, ALLOCATABLE :: a_base(:, :)
  EXTERNAL :: ZGEEVX_D, ZLACPY

  ALLOCATE(a_base(lda, n))
  CALL ZLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    CALL ZGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad(1, 1, 1), lda, w, wd(1, 1), &
         vl, vld(1, 1, 1), ldvl, vr, vrd(1, 1, 1), ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(1, 1), lwork, rwork, rworkd(1, 1), info)
    DEALLOCATE(a_base)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    CALL ZGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad(idir, 1, 1), lda, w, wd(idir, 1), &
         vl, vld(idir, 1, 1), ldvl, vr, vrd(idir, 1, 1), ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), info)
  END DO
  DEALLOCATE(a_base)

END SUBROUTINE ZGEEVX_DV
