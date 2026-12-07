!  ZGGEV_BV: vector reverse mode — loops over directions calling ZGGEV_B.
!
!  =====================================================================
SUBROUTINE ZGGEV_BV(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                    alpha, alphad, beta, betad, &
                    vl, vld, ldvl, vr, vrd, ldvr, &
                    work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, lda, *), bd(ndir, ldb, *)
  COMPLEX*16, INTENT(INOUT) :: b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: alpha(*), beta(*)
  COMPLEX*16, INTENT(IN) :: alphad(ndir, *), betad(ndir, *)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, *), vr(ldvr, *)
  COMPLEX*16, INTENT(IN) :: vld(ndir, ldvl, *), vrd(ndir, ldvr, *)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)

  INTEGER :: idir, i, j
  COMPLEX*16, ALLOCATABLE :: a_copy(:,:), b_copy(:,:)
  COMPLEX*16, ALLOCATABLE :: ad_tmp(:,:), bd_tmp(:,:)
  COMPLEX*16, ALLOCATABLE :: alphad_tmp(:), betad_tmp(:)
  COMPLEX*16, ALLOCATABLE :: vld_tmp(:,:), vrd_tmp(:,:)

  EXTERNAL :: ZGGEV_B, ZLACPY

  info = 0
  IF (n <= 0 .OR. ndir < 1) RETURN

  ALLOCATE(a_copy(lda, n), b_copy(ldb, n))
  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  ALLOCATE(alphad_tmp(n), betad_tmp(n))
  ALLOCATE(vld_tmp(ldvl, n), vrd_tmp(ldvr, n))

  CALL ZLACPY('A', n, n, a, lda, a_copy, lda)
  CALL ZLACPY('A', n, n, b, ldb, b_copy, ldb)

  DO idir = 1, ndir
    DO i = 1, n
      alphad_tmp(i) = alphad(idir, i)
      betad_tmp(i) = betad(idir, i)
    END DO
    DO j = 1, n
      DO i = 1, n
        vld_tmp(i, j) = vld(idir, i, j)
        vrd_tmp(i, j) = vrd(idir, i, j)
      END DO
    END DO

    CALL ZLACPY('A', n, n, a_copy, lda, a, lda)
    CALL ZLACPY('A', n, n, b_copy, ldb, b, ldb)

    CALL ZGGEV_B(jobvl, jobvr, n, a, ad_tmp, lda, b, bd_tmp, ldb, &
                 alpha, alphad_tmp, beta, betad_tmp, &
                 vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, &
                 work, workd, lwork, rwork, rworkd, info)
    IF (info /= 0) THEN
      DEALLOCATE(a_copy, b_copy, ad_tmp, bd_tmp, alphad_tmp, betad_tmp, vld_tmp, vrd_tmp)
      RETURN
    END IF

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_tmp(i, j)
        bd(idir, i, j) = bd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(a_copy, b_copy, ad_tmp, bd_tmp, alphad_tmp, betad_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE ZGGEV_BV
