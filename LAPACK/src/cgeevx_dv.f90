!  CGEEVX_DV: vector forward mode — restore A before each CGEEVX_D.
!
!  =====================================================================
SUBROUTINE CGEEVX_DV(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE
  ! TODO: Implement left eigenvector derivatives, see Giles (2008), Sec. 6.

  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n, ndir
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  REAL, INTENT(OUT) :: abnrm
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(IN) :: ad(ndir, n, lda)
  COMPLEX, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: vl(ldvl, n), vld(ndir, ldvl, n)
  COMPLEX, INTENT(OUT) :: vr(ldvr, n), vrd(ndir, ldvr, n)
  REAL, INTENT(OUT) :: scale(*), rconde(*), rcondv(*)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LWORK), ndir)

  INTEGER :: idir, i, j
  COMPLEX, ALLOCATABLE :: a_base(:, :)
  COMPLEX, ALLOCATABLE :: ad_tmp(:, :), vld_tmp(:, :), vrd_tmp(:, :)
  COMPLEX :: wd_tmp(n)
  EXTERNAL :: CGEEVX_D, CLACPY

  ALLOCATE(a_base(lda, n))
  ALLOCATE(ad_tmp(n, lda), vld_tmp(ldvl, n), vrd_tmp(ldvr, n))
  CALL CLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL CLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(1, i, j)
      END DO
    END DO
    CALL CGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad_tmp, lda, w, wd_tmp, &
         vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(1, 1), lwork, rwork, rworkd(1, 1), info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvl
        vld(1, i, j) = vld_tmp(i, j)
      END DO
      DO i = 1, ldvr
        vrd(1, i, j) = vrd_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(a_base, ad_tmp, vld_tmp, vrd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL CLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
      END DO
    END DO
    CALL CGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad_tmp, lda, w, wd_tmp, &
         vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(1, idir), lwork, rwork, rworkd(1, idir), info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvl
        vld(idir, i, j) = vld_tmp(i, j)
      END DO
      DO i = 1, ldvr
        vrd(idir, i, j) = vrd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(a_base, ad_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE CGEEVX_DV
