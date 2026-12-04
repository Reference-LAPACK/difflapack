!  DGEESX_DV: vector forward mode — restore A before each DGEESX_D.
!
!  =====================================================================
SUBROUTINE DGEESX_DV(jobvs, sort, select, sense, n, a, ad, lda, sdim, &
                     wr, wrd, wi, wid, vs, vsd, ldvs, rconde, rcondv, &
                     work, workd, lwork, iwork, liwork, bwork, info, ndir)
  IMPLICIT NONE
  ! TODO: Implement Schur vector derivatives via Sylvester equation
  ! (TP - PT = G - dT). Currently only eigenvalue derivatives are computed.

  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, n, lda)
  DOUBLE PRECISION, INTENT(OUT) :: wr(n), wrd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: wi(n), wid(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: vs(ldvs, n), vsd(ndir, ldvs, n)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  INTEGER :: idir, i, j
  DOUBLE PRECISION, ALLOCATABLE :: a_base(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: ad_tmp(:,:), vsd_tmp(:,:)
  DOUBLE PRECISION :: wrd_tmp(n), wid_tmp(n), wi_tmp(n)
  DOUBLE PRECISION :: rconde_tmp, rcondv_tmp
  EXTERNAL :: DGEESX_D, DLACPY

  ALLOCATE(a_base(lda, n))
  ALLOCATE(ad_tmp(n, lda), vsd_tmp(ldvs, n))
  CALL DLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL DLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(1, i, j)
      END DO
    END DO
    CALL DGEESX_D(jobvs, sort, select, sense, n, a, ad_tmp, lda, sdim, wr, wrd_tmp, &
         wi, wid_tmp, vs, vsd_tmp, ldvs, rconde, rcondv, &
         work, workd(1, 1), lwork, iwork, liwork, bwork, info)
    wrd(1, 1:n) = wrd_tmp(1:n)
    wid(1, 1:n) = wid_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvs
        vsd(1, i, j) = vsd_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(a_base, ad_tmp, vsd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL DLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
      END DO
    END DO
    CALL DGEESX_D(jobvs, sort, select, sense, n, a, ad_tmp, lda, sdim, wr, wrd_tmp, &
         wi, wid_tmp, vs, vsd_tmp, ldvs, rconde_tmp, rcondv_tmp, &
         work, workd(1, idir), lwork, iwork, liwork, bwork, info)
    wrd(idir, 1:n) = wrd_tmp(1:n)
    wid(idir, 1:n) = wid_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvs
        vsd(idir, i, j) = vsd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(a_base, ad_tmp, vsd_tmp)

END SUBROUTINE DGEESX_DV
