! DGEES_BV
SUBROUTINE DGEES_BV(jobvs, sort, select, n, a, ad, lda, sdim, wr, wrd, &
                    wi, wid, vs, vsd, ldvs, work, workd, lwork, bwork, info, ndir)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint via Sylvester equation, see Kao & Hennequin (2020), Eqs. 10-11.
  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, lda, n), wr(*), wi(*), vs(ldvs, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(ndir, n), wid(ndir, n), vsd(ndir, ldvs, n)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select
  DOUBLE PRECISION, ALLOCATABLE :: ac(:,:), adb(:,:), wr_tmp(:), wi_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: wrd_loc(:), wid_loc(:), vlc(:,:), vlcd(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: work_tmp(:)
  INTEGER :: i, j, ii, jj, idir, info_d
  LOGICAL :: LSAME, use_vs
  DOUBLE PRECISION :: vjp
  EXTERNAL :: DGEES, DGEES_D, LSAME

  info = 0
  use_vs = LSAME(jobvs, 'V')
  ALLOCATE(ac(n, n), adb(n, n), wr_tmp(n), wi_tmp(n), wrd_loc(n), wid_loc(n))
  ALLOCATE(vlc(n, n), vlcd(n, n), work_tmp(lwork))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO
  CALL DGEES(jobvs, sort, select, n, ac, n, sdim, wr, wi, vs, ldvs, work, lwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_loc, wid_loc, vlc, vlcd, work_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = 0.0D0
      END DO
    END DO
    DO jj = 1, n
      DO ii = 1, n
        DO j = 1, n
          DO i = 1, n
            ac(i, j) = a(i, j)
            adb(i, j) = 0.0D0
          END DO
        END DO
        adb(ii, jj) = 1.0D0
        work_tmp(1:lwork) = workd(idir, 1:lwork)
        CALL DGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wr_tmp, wrd_loc, &
                     wi_tmp, wid_loc, vlc, vlcd, n, work, work_tmp, lwork, bwork, info_d)
        workd(idir, 1:lwork) = work_tmp(1:lwork)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_loc, wid_loc, vlc, vlcd, work_tmp)
          RETURN
        END IF
        vjp = 0.0D0
        DO i = 1, n
          vjp = vjp + wrd(idir, i) * wrd_loc(i) + wid(idir, i) * wid_loc(i)
        END DO
        IF (use_vs) THEN
          DO j = 1, n
            DO i = 1, n
              vjp = vjp + vsd(idir, i, j) * vlcd(i, j)
            END DO
          END DO
        END IF
        ad(idir, ii, jj) = vjp
      END DO
    END DO
  END DO
  DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_loc, wid_loc, vlc, vlcd, work_tmp)
END SUBROUTINE DGEES_BV
