! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.com/license.html
!
!=================================================================================================================
 module mpas_atmphys_spp
 use mpas_kind_types
 use mpas_pool_routines

 use mpas_atmphys_vars
 use module_mp_tempo_cfgs,only: ty_tempo_cfgs

 implicit none
 private
 public:: spp_pattern_from_MPAS, &
          init_spp_mp,           &
          init_spp_rad,          &
          spp_rad_perturb_re


!MPAS interface between the SPP perturbation patterns of the stochastic_physics package and the physics schemes.
!
! subroutines in mpas_atmphys_spp:
! --------------------------------
! spp_pattern_from_MPAS : copy the SPP pattern of one scheme to a local physics array.
! init_spp_mp           : initialization of SPP for the TEMPO microphysics scheme.
! init_spp_rad          : initialization of SPP for the RRTMG radiation codes.
! spp_rad_perturb_re    : SPP perturbations of the cloud effective radii used by the RRTMG radiation codes.


 contains


!=================================================================================================================
 subroutine spp_pattern_from_MPAS(configs,diag_physics,spp_scheme,pattern,spp_flag,its,ite)
!=================================================================================================================
!copies the SPP pattern of spp_scheme to pattern and sets spp_flag = 1 when do_spp is true and
!config_spp_<spp_scheme> > 0; otherwise spp_flag = 0.

!input arguments:
 type(mpas_pool_type),intent(in):: configs
 type(mpas_pool_type),intent(in):: diag_physics
 character(len=*),intent(in):: spp_scheme
 integer,intent(in):: its,ite

!inout arguments:
 real(kind=RKIND),intent(inout),dimension(ims:ime,kms:kme,jms:jme):: pattern

!output arguments:
 integer,intent(out):: spp_flag

!local variables and pointers:
 integer:: i,k,j
 logical,pointer:: do_spp
 integer,pointer:: config_spp
 real(kind=RKIND),dimension(:,:),pointer:: stoch_pattern_spp

!-----------------------------------------------------------------------------------------------------------------

 spp_flag = 0
 call mpas_pool_get_config(configs,'do_spp',do_spp)
 call mpas_pool_get_config(configs,'config_spp_'//trim(spp_scheme),config_spp)
 if(.not.do_spp .or. config_spp <= 0) return

 call mpas_pool_get_array(diag_physics,'stoch_pattern_spp_'//trim(spp_scheme),stoch_pattern_spp)
 do j = jts,jte
 do k = kts,kte
 do i = its,ite
    pattern(i,k,j) = stoch_pattern_spp(k,i)
 enddo
 enddo
 enddo
 spp_flag = 1

 end subroutine spp_pattern_from_MPAS

!=================================================================================================================
 subroutine init_spp_mp(configs,tempo_cfgs)
!=================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in):: configs

!inout arguments:
 type(ty_tempo_cfgs),intent(inout):: tempo_cfgs

!local variables and pointers:
 character(len=StrKIND):: errmsg
 integer:: errflg
 logical,pointer:: do_spp,config_tempo_hailaware
 integer,pointer:: config_spp_mp
 real(kind=RKIND),pointer:: config_spp_mp_prt,config_spp_mp_stddev_cutoff

!-----------------------------------------------------------------------------------------------------------------

 call mpas_pool_get_config(configs,'do_spp',do_spp)
 call mpas_pool_get_config(configs,'config_spp_mp',config_spp_mp)
 if(.not.do_spp .or. config_spp_mp <= 0) return

 call mpas_pool_get_config(configs,'config_spp_mp_prt',config_spp_mp_prt)
 call mpas_pool_get_config(configs,'config_spp_mp_stddev_cutoff',config_spp_mp_stddev_cutoff)
 call mpas_pool_get_config(configs,'config_tempo_hailaware',config_tempo_hailaware)

 call tempo_cfgs%set_spp_options(spp_mp=config_spp_mp,spp_amplitude=config_spp_mp_prt, &
                                 spp_stddev_cutoff=config_spp_mp_stddev_cutoff,errflg=errflg,errmsg=errmsg)
 if(errflg /= 0) call mpas_log_write(trim(errmsg),messageType=MPAS_LOG_CRIT)

 if(btest(config_spp_mp,0) .and. config_tempo_hailaware) &
    call mpas_log_write('config_spp_mp includes 1 (graupel intercept), which has no effect when ' // &
                        'config_tempo_hailaware = true',messageType=MPAS_LOG_WARN)

 end subroutine init_spp_mp

!=================================================================================================================
 subroutine init_spp_rad(configs)
!=================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in):: configs

!local pointers:
 logical,pointer:: do_spp
 integer,pointer:: config_spp_rad

!-----------------------------------------------------------------------------------------------------------------

 call mpas_pool_get_config(configs,'do_spp',do_spp)
 call mpas_pool_get_config(configs,'config_spp_rad',config_spp_rad)
 if(.not.do_spp .or. config_spp_rad /= 1) return

!has_reqc, has_reqi, and has_reqs are set to 1 in mpas_atmphys_manager only when config_microp_re = true, the
!cloud microphysics scheme computes the effective radii, and the radiation schemes are rrtmg_lw and rrtmg_sw:
 if(has_reqc == 0 .or. has_reqi == 0 .or. has_reqs == 0) &
    call mpas_log_write('config_spp_rad = 1 requires config_microp_re = true, a cloud microphysics scheme ' // &
                        'that computes the cloud effective radii, and config_radt_lw_scheme = rrtmg_lw and ' // &
                        'config_radt_sw_scheme = rrtmg_sw', messageType=MPAS_LOG_CRIT)

 end subroutine init_spp_rad

!=================================================================================================================
 subroutine spp_rad_perturb_re(configs,diag_physics,its,ite)
!=================================================================================================================
!the effective radii of cloud water, cloud ice, and snow are multiplied by (1 - pattern_spp_rad). only the local
!arrays recloud_p, reice_p, and resnow_p are perturbed.

!input arguments:
 type(mpas_pool_type),intent(in):: configs
 type(mpas_pool_type),intent(in):: diag_physics
 integer,intent(in):: its,ite

!local variables:
 integer:: i,k,j,spp_rad

!-----------------------------------------------------------------------------------------------------------------

 call spp_pattern_from_MPAS(configs,diag_physics,'rad',pattern_spp_rad,spp_rad,its,ite)
 if(spp_rad == 0) return

 do j = jts,jte
 do k = kts,kte
 do i = its,ite
!perturbed cloud water and cloud ice radii stay within the RRTMG limits:
    recloud_p(i,k,j) = min(recloud_p(i,k,j) * (1._RKIND - pattern_spp_rad(i,k,j)), 59.9e-6_RKIND)
    reice_p(i,k,j)   = min(reice_p(i,k,j)   * (1._RKIND - pattern_spp_rad(i,k,j)), 139.9e-6_RKIND)
    resnow_p(i,k,j)  = resnow_p(i,k,j)  * (1._RKIND - pattern_spp_rad(i,k,j))
 enddo
 enddo
 enddo

 end subroutine spp_rad_perturb_re

!=================================================================================================================
 end module mpas_atmphys_spp
!=================================================================================================================
