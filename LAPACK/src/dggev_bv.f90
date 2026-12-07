!  DGGEV_BV: vector reverse mode — loops over directions calling DGGEV_B,
!  accumulating AD and BD.
!
!  =====================================================================
SUBROUTINE DGGEV_BV(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                    alphar, alphard, alphai, alphaid, beta, betad, &
                    vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, lda, *), bd(ndir, ldb, *)
  DOUBLE PRECISION, INTENT(INOUT) :: b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: alphar(*), alphai(*), beta(*)
  DOUBLE PRECISION, INTENT(IN) :: alphard(ndir, *), alphaid(ndir, *), betad(ndir, *)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, *), vr(ldvr, *)
  DOUBLE PRECISION, INTENT(IN) :: vld(ndir, ldvl, *), vrd(ndir, ldvr, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)

  INTEGER :: idir, i, j
  DOUBLE PRECISION, ALLOCATABLE :: a_copy(:,:), b_copy(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: ad_tmp(:,:), bd_tmp(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: alphard_tmp(:), alphaid_tmp(:), betad_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: vld_tmp(:,:), vrd_tmp(:,:)

  EXTERNAL :: DGGEV_B, DLACPY

  info = 0
  IF (n <= 0 .OR. ndir < 1) RETURN

  ALLOCATE(a_copy(lda, n), b_copy(ldb, n))
  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  ALLOCATE(alphard_tmp(n), alphaid_tmp(n), betad_tmp(n))
  ALLOCATE(vld_tmp(ldvl, n), vrd_tmp(ldvr, n))

  CALL DLACPY('A', n, n, a, lda, a_copy, lda)
  CALL DLACPY('A', n, n, b, ldb, b_copy, ldb)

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

    CALL DLACPY('A', n, n, a_copy, lda, a, lda)
    CALL DLACPY('A', n, n, b_copy, ldb, b, ldb)

    CALL DGGEV_B(jobvl, jobvr, n, a, ad_tmp, lda, b, bd_tmp, ldb, &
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

END SUBROUTINE DGGEV_BV
