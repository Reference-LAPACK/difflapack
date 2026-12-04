!  DGEEVX_DV: vector forward mode — restore A before each DGEEVX_D.
!
!  =====================================================================
SUBROUTINE DGEEVX_DV(balanc, jobvl, jobvr, sense, n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, iwork, info, ndir)
  IMPLICIT NONE
  ! TODO: Implement eigenvector derivatives for complex conjugate pairs
  ! and left eigenvector derivatives, see Giles (2008), Sec. 6.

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

  INTEGER :: idir, ii, jj
  DOUBLE PRECISION, ALLOCATABLE :: a_base(:, :), ad_tmp(:, :), vld_tmp(:, :), vrd_tmp(:, :)
  DOUBLE PRECISION :: wrd_tmp(n), wid_tmp(n)
  EXTERNAL :: DGEEVX_D, DLACPY

  ALLOCATE(a_base(lda, n), ad_tmp(lda, n), vld_tmp(ldvl, n), vrd_tmp(ldvr, n))
  CALL DLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL DLACPY('A', n, n, a_base, lda, a, lda)
    DO jj = 1, n
      DO ii = 1, n
        ad_tmp(ii, jj) = ad(1, ii, jj)
      END DO
    END DO
    CALL DGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad_tmp, lda, wr, wrd_tmp, wi, wid_tmp, &
         vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(1, 1), lwork, iwork, info)
    wrd(1, 1:n) = wrd_tmp(1:n)
    wid(1, 1:n) = wid_tmp(1:n)
    DO jj = 1, n
      DO ii = 1, ldvl
        vld(1, ii, jj) = vld_tmp(ii, jj)
      END DO
      DO ii = 1, ldvr
        vrd(1, ii, jj) = vrd_tmp(ii, jj)
      END DO
    END DO
    DEALLOCATE(a_base, ad_tmp, vld_tmp, vrd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL DLACPY('A', n, n, a_base, lda, a, lda)
    DO jj = 1, n
      DO ii = 1, n
        ad_tmp(ii, jj) = ad(idir, ii, jj)
      END DO
    END DO
    CALL DGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad_tmp, lda, wr, wrd_tmp, wi, wid_tmp, &
         vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
         work, workd(1, idir), lwork, iwork, info)
    wrd(idir, 1:n) = wrd_tmp(1:n)
    wid(idir, 1:n) = wid_tmp(1:n)
    DO jj = 1, n
      DO ii = 1, ldvl
        vld(idir, ii, jj) = vld_tmp(ii, jj)
      END DO
      DO ii = 1, ldvr
        vrd(idir, ii, jj) = vrd_tmp(ii, jj)
      END DO
    END DO
  END DO
  DEALLOCATE(a_base, ad_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE DGEEVX_DV
