!  SGGEV_DV: vector forward mode — loops over directions calling SGGEV_D.
!
!  =====================================================================
SUBROUTINE SGGEV_DV(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                    alphar, alphard, alphai, alphaid, beta, betad, &
                    vl, vld, ldvl, vr, vrd, ldvr, work, lwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  REAL, INTENT(IN) :: ad(ndir, lda, *), bd(ndir, ldb, *)
  REAL, INTENT(OUT) :: alphar(*), alphard(ndir, *), alphai(*), alphaid(ndir, *)
  REAL, INTENT(OUT) :: beta(*), betad(ndir, *)
  REAL, INTENT(OUT) :: vl(ldvl, *), vld(ndir, ldvl, *)
  REAL, INTENT(OUT) :: vr(ldvr, *), vrd(ndir, ldvr, *)
  REAL, INTENT(INOUT) :: work(*)

  INTEGER :: idir, i, j
  REAL, ALLOCATABLE :: a_base(:,:), b_base(:,:)
  REAL, ALLOCATABLE :: ad_tmp(:,:), bd_tmp(:,:)
  REAL, ALLOCATABLE :: vld_tmp(:,:), vrd_tmp(:,:)
  REAL :: alphard_tmp(n), alphaid_tmp(n), betad_tmp(n)

  EXTERNAL :: SGGEV_D, SLACPY

  info = 0
  IF (n <= 0 .OR. ndir < 1) RETURN

  ALLOCATE(a_base(lda, n), b_base(ldb, n))
  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  ALLOCATE(vld_tmp(ldvl, n), vrd_tmp(ldvr, n))

  CALL SLACPY('A', n, n, a, lda, a_base, lda)
  CALL SLACPY('A', n, n, b, ldb, b_base, ldb)

  DO idir = 1, ndir
    CALL SLACPY('A', n, n, a_base, lda, a, lda)
    CALL SLACPY('A', n, n, b_base, ldb, b, ldb)

    DO j = 1, n
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
        bd_tmp(i, j) = bd(idir, i, j)
      END DO
    END DO

    CALL SGGEV_D(jobvl, jobvr, n, a, ad_tmp, lda, b, bd_tmp, ldb, &
                 alphar, alphard_tmp, alphai, alphaid_tmp, beta, betad_tmp, &
                 vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, work, lwork, info)
    IF (info /= 0) THEN
      DEALLOCATE(a_base, b_base, ad_tmp, bd_tmp, vld_tmp, vrd_tmp)
      RETURN
    END IF

    DO i = 1, n
      alphard(idir, i) = alphard_tmp(i)
      alphaid(idir, i) = alphaid_tmp(i)
      betad(idir, i) = betad_tmp(i)
    END DO
    DO j = 1, n
      DO i = 1, n
        vld(idir, i, j) = vld_tmp(i, j)
        vrd(idir, i, j) = vrd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(a_base, b_base, ad_tmp, bd_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE SGGEV_DV
