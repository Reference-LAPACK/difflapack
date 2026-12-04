SUBROUTINE DGEES_B(jobvs, sort, select, n, a, ad, lda, sdim, wr, wrd, &
                   wi, wid, vs, vsd, ldvs, work, workd, lwork, bwork, info)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint via Sylvester equation, see Kao & Hennequin (2020), Eqs. 10-11.
  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *), wr(*), wi(*), vs(ldvs, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(*), wid(*), vsd(ldvs, *)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  DOUBLE PRECISION, ALLOCATABLE :: ac(:,:), adb(:,:), wr_tmp(:), wi_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: wrd_tmp(:), wid_tmp(:), vlc(:,:), vlcd(:,:), wk(:)
  INTEGER :: i, j, ii, jj, info_d
  LOGICAL :: LSAME, use_vs
  DOUBLE PRECISION :: vjp
  EXTERNAL :: DGEES, DGEES_D, LSAME

  info = 0
  use_vs = LSAME(jobvs, 'V')

  ALLOCATE(ac(n, n), adb(n, n), wr_tmp(n), wi_tmp(n), wrd_tmp(n), wid_tmp(n))
  ALLOCATE(vlc(n, n), vlcd(n, n), wk(lwork))

  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO

  CALL DGEES(jobvs, sort, select, n, ac, n, sdim, wr, wi, vs, ldvs, wk, lwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_tmp, wid_tmp, vlc, vlcd, wk)
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = 0.0D0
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

      CALL DGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wr_tmp, wrd_tmp, &
                   wi_tmp, wid_tmp, vlc, vlcd, n, wk, workd, lwork, bwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_tmp, wid_tmp, vlc, vlcd, wk)
        RETURN
      END IF

      vjp = 0.0D0
      DO i = 1, n
        vjp = vjp + wrd(i) * wrd_tmp(i) + wid(i) * wid_tmp(i)
      END DO
      IF (use_vs) THEN
        DO j = 1, n
          DO i = 1, n
            vjp = vjp + vsd(i, j) * vlcd(i, j)
          END DO
        END DO
      END IF

      ad(ii, jj) = vjp
    END DO
  END DO

  DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_tmp, wid_tmp, vlc, vlcd, wk)
END SUBROUTINE DGEES_B
