SUBROUTINE DGEEVX_B(balanc, jobvl, jobvr, sense, n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, iwork, info)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint formula, see Giles (2008), Sec. 6.
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  INTEGER, INTENT(INOUT) :: iwork(*)
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *), wr(*), wi(*), vl(ldvl, *), vr(ldvr, *), scale(*), abnrm, rconde(*), rcondv(*)
  DOUBLE PRECISION, INTENT(IN) :: wrd(*), wid(*), vld(ldvl, *), vrd(ldvr, *)

  DOUBLE PRECISION, ALLOCATABLE :: ac(:,:), adb(:,:), wrc(:), wic(:), wrcd(:), wicd(:), vlc(:, :), vrc(:, :), vlcd(:, :), vrcd(:, :), wk(:), sc(:), rcde(:), rcdv(:)
  DOUBLE PRECISION :: abnrmc
  INTEGER :: i, j, ii, jj, iloc, ihic, info_d
  LOGICAL :: LSAME, use_vl, use_vr
  EXTERNAL :: DGEEVX, DGEEVX_D, LSAME

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  ALLOCATE(ac(n,n), adb(n,n), wrc(n), wic(n), wrcd(n), wicd(n), vlc(n,n), vrc(n,n), vlcd(n,n), vrcd(n,n), wk(lwork), sc(n), rcde(n), rcdv(n))
  DO j = 1, n
    DO i = 1, n
      ac(i,j) = a(i,j)
    END DO
  END DO
  CALL DGEEVX(balanc, jobvl, jobvr, sense, n, ac, n, wr, wi, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, wk, lwork, iwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd, wk, sc, rcde, rcdv)
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      ad(i,j) = 0.0D0
    END DO
  END DO

  DO jj = 1, n
    DO ii = 1, n
      DO j = 1, n
        DO i = 1, n
          ac(i,j) = a(i,j)
          adb(i,j) = 0.0D0
        END DO
      END DO
      adb(ii,jj) = 1.0D0

      CALL DGEEVX_D(balanc, jobvl, jobvr, sense, n, ac, adb, n, wrc, wrcd, wic, wicd, vlc, vlcd, n, vrc, vrcd, n, iloc, ihic, sc, abnrmc, rcde, rcdv, wk, workd, lwork, iwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd, wk, sc, rcde, rcdv)
        RETURN
      END IF

      ad(ii,jj) = 0.0D0
      DO i = 1, n
        ad(ii,jj) = ad(ii,jj) + wrd( i) * wrcd(i) + wid( i) * wicd(i)
      END DO
      IF (use_vl) THEN
        DO j = 1, n
          DO i = 1, n
            ad(ii,jj) = ad(ii,jj) + vld(i, j) * vlcd(i,j)
          END DO
        END DO
      END IF
      IF (use_vr) THEN
        DO j = 1, n
          DO i = 1, n
            ad(ii,jj) = ad(ii,jj) + vrd(i, j) * vrcd(i,j)
          END DO
        END DO
      END IF
    END DO
  END DO

  DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd, wk, sc, rcde, rcdv)
END SUBROUTINE DGEEVX_B

