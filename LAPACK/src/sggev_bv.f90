!  SGGEV_BV: vector reverse mode — loops over directions calling SGGEV_B.
!
!  =====================================================================
SUBROUTINE SGGEV_BV(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                    alphar, alphard, alphai, alphaid, beta, betad, &
                    vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(OUT) :: ad(ndir, lda, *), bd(ndir, ldb, *)
  REAL, INTENT(INOUT) :: b(ldb, *)
  REAL, INTENT(OUT) :: alphar(*), alphai(*), beta(*)
  REAL, INTENT(IN) :: alphard(ndir, *), alphaid(ndir, *), betad(ndir, *)
  REAL, INTENT(OUT) :: vl(ldvl, *), vr(ldvr, *)
  REAL, INTENT(IN) :: vld(ndir, ldvl, *), vrd(ndir, ldvr, *)
  REAL, INTENT(INOUT) :: work(*), workd(*)

  INTEGER :: idir, i, j
  REAL, ALLOCATABLE :: a_copy(:,:), b_copy(:,:)
  REAL, ALLOCATABLE :: ad_tmp(:,:), bd_tmp(:,:)
  REAL, ALLOCATABLE :: alphard_tmp(:), alphaid_tmp(:), betad_tmp(:)
  REAL, ALLOCATABLE :: vld_tmp(:,:), vrd_tmp(:,:)

  EXTERNAL :: SGGEV_B, SLACPY

  info = 0
  IF (n <= 0 .OR. ndir < 1) RETURN

  ALLOCATE(a_copy(lda, n), b_copy(ldb, n))
  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  ALLOCATE(alphard_tmp(n), alphaid_tmp(n), betad_tmp(n))
  ALLOCATE(vld_tmp(ldvl, n), vrd_tmp(ldvr, n))

  CALL SLACPY('A', n, n, a, lda, a_copy, lda)
  CALL SLACPY('A', n, n, b, ldb, b_copy, ldb)

  DO idir = 1, ndir
    DO i = 1, n
      alphard_tmp(i) = alphard(idir, i)
      alphaid_tmp(i) = alphaid(idir, i)
      betad_tmp(i) = betad(idir, i)
    END DO
    DO j = 1, n
      DO i = 1, n
        vld_tmp(i, j) = vld(idir, i, j)
        vrd_tmp(i, j) = vrd(idir, i, j)
      END DO
    END DO

    CALL SLACPY('A', n, n, a_copy, lda, a, lda)
    CALL SLACPY('A', n, n, b_copy, ldb, b, ldb)

    CALL SGGEV_B(jobvl, jobvr, n, a, ad_tmp, lda, b, bd_tmp, ldb, &
                 alphar, alphard_tmp, alphai, alphaid_tmp, beta, betad_tmp, &
                 vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, work, workd, lwork, info)
    IF (info /= 0) THEN
      DEALLOCATE(a_copy, b_copy, ad_tmp, bd_tmp, alphard_tmp, alphaid_tmp, betad_tmp, vld_tmp, vrd_tmp)
      RETURN
    END IF

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_tmp(i, j)
        bd(idir, i, j) = bd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(a_copy, b_copy, ad_tmp, bd_tmp, alphard_tmp, alphaid_tmp, betad_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE SGGEV_BV
