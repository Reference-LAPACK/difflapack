!  DGGEV_DV: vector forward mode — loops over directions calling DGGEV_D.
!
!  =====================================================================
SUBROUTINE DGGEV_DV(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                    alphar, alphard, alphai, alphaid, beta, betad, &
                    vl, vld, ldvl, vr, vrd, ldvr, work, lwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, lda, *), bd(ndir, ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: alphar(*), alphard(ndir, *), alphai(*), alphaid(ndir, *)
  DOUBLE PRECISION, INTENT(OUT) :: beta(*), betad(ndir, *)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, *), vld(ndir, ldvl, *)
  DOUBLE PRECISION, INTENT(OUT) :: vr(ldvr, *), vrd(ndir, ldvr, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)

  INTEGER :: idir, i, j
  DOUBLE PRECISION, ALLOCATABLE :: a_base(:,:), b_base(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: ad_tmp(:,:), bd_tmp(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vld_tmp(:,:), vrd_tmp(:,:)
  DOUBLE PRECISION :: alphard_tmp(n), alphaid_tmp(n), betad_tmp(n)

  EXTERNAL :: DGGEV_D, DLACPY

  info = 0
  IF (n <= 0 .OR. ndir < 1) RETURN

  ALLOCATE(a_base(lda, n), b_base(ldb, n))
  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  ALLOCATE(vld_tmp(ldvl, n), vrd_tmp(ldvr, n))

  CALL DLACPY('A', n, n, a, lda, a_base, lda)
  CALL DLACPY('A', n, n, b, ldb, b_base, ldb)

  DO idir = 1, ndir
    CALL DLACPY('A', n, n, a_base, lda, a, lda)
    CALL DLACPY('A', n, n, b_base, ldb, b, ldb)

    DO j = 1, n
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
        bd_tmp(i, j) = bd(idir, i, j)
      END DO
    END DO

    CALL DGGEV_D(jobvl, jobvr, n, a, ad_tmp, lda, b, bd_tmp, ldb, &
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

END SUBROUTINE DGGEV_DV
