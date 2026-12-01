import fitsio
import numpy as np

from desitarget.targetmask import desi_mask, scnd_mask, mws_mask, bgs_mask


target_classes = ["QSO", "LRG", "ELG", "BGS_ANY", "MWS_ANY"]
names_1b = [n for n in mws_mask.names() if "BRIGHT1B" in mws_mask[n]._extra["obsconditions"]]
mask_mws_1b = 0
for n in names_1b:
    mask_mws_1b |= mws_mask[n]

def make_floc_from_tileid(tile_dir, tileid, ext="fits.gz"):
    id_short = str(tileid // 1000).zfill(3)
    floc = tile_dir / id_short / f"fiberassign-{str(tileid).zfill(6)}.{ext}"
    # print(floc)
    if floc.exists():
        return floc

    
def get_stats_single(floc):
    assigned = {s: 0 for s in target_classes}
    potential = {s: 0 for s in target_classes}
    with fitsio.FITS(floc) as h:
        # print(h)
        # print(h["POTENTIAL_ASSIGNMENTS"])
        assign = h["FIBERASSIGN"].read(columns=["TARGETID", "DESI_TARGET", "MWS_TARGET"])
    
        # These used for determining potential assignments
        all_targ = h["TARGETS"].read(columns=["TARGETID", "DESI_TARGET", "MWS_TARGET"])
        
        # pot_tids = h["POTENTIAL_ASSIGNMENTS"].read(columns=["TARGETID"])["TARGETID"]
        pot_tids = h["POTENTIAL_ASSIGNMENTS"]["TARGETID"][:]
        # print(pot_tids)
        all_targ = all_targ[np.isin(all_targ["TARGETID"], pot_tids)]
        
        for n in target_classes:
            is_class = (assign["DESI_TARGET"] & desi_mask[n]) != 0
            is_potential = (all_targ["DESI_TARGET"] & desi_mask[n]) != 0
    
            # As long as this isn't run on BACKUP tiles these shouldn't matter.
            # None of the MWS should have any BACKUP targets set, but even if they
            # do in order to appear on DARK/BRIGHT they need another bit set.
            # if "MWS" in n:
            #     # Really need to do this to ex
            #     for b in backup_names:
            #         is_backup = (assign["MWS_TARGET"] & mws_mask[b]) != 0
            #         is_backup_pot = (assign["MWS_TARGET"] & mws_mask[b]) != 0
            #         # print(b, np.sum(is_backup))
            #         nums[b] += np.sum(is_backup)
    
            #         # BACKUP targets fall under MWS_ANY but here we're going
            #         # to exclude them from reporting MWS targets.
            #         is_class &= ~is_backup
            assigned[n] += np.sum(is_class)
            potential[n] += np.sum(is_potential)

    return assigned, potential

def get_stats_byfiber(floc):
    assigned = {s: 0 for s in target_classes}
    potential = {s: 0 for s in target_classes}
    with fitsio.FITS(floc) as h:
        assign = h["FIBERASSIGN"].read(columns=["TARGETID", "DESI_TARGET", "MWS_TARGET", "FIBER"])
    
        # These used for determining potential assignments
        all_targ = h["TARGETS"].read(columns=["TARGETID", "DESI_TARGET", "MWS_TARGET"])
        pot = h["POTENTIAL_ASSIGNMENTS"]["TARGETID", "FIBER"][:]
    
        for n in target_classes:
            is_class = (assign["DESI_TARGET"] & desi_mask[n]) != 0
            is_potential = (all_targ["DESI_TARGET"] & desi_mask[n]) != 0
    
            # Unique assigned fibers where the target is of that class.
            assigned[n] += len(np.unique(assign[is_class]["FIBER"]))
            # Unique fibers where that fiber has a reachable target that is of this class
            potential[n] += len(np.unique(pot["FIBER"][np.isin(pot["TARGETID"], all_targ[is_potential]["TARGETID"])]))
    return assigned, potential

def get_stats_bytargetid(floc, target_classes):
    assigned = {n: [] for n in target_classes}
    potential = {n: [] for n in target_classes}
    with fitsio.FITS(floc) as h:
        assign = h["FIBERASSIGN"].read(columns=["TARGETID", "DESI_TARGET", "MWS_TARGET", "BGS_TARGET", "FIBER"])
    
        # These used for determining potential assignments
        all_targ = h["TARGETS"].read(columns=["TARGETID", "DESI_TARGET", "BGS_TARGET", "MWS_TARGET"])
        pot = h["POTENTIAL_ASSIGNMENTS"]["TARGETID", "FIBER"][:]
        keep_from_all = np.isin(all_targ["TARGETID"], pot["TARGETID"])
        
        for n in target_classes:
            is_class = (assign["DESI_TARGET"] & desi_mask[n]) != 0
            is_potential = (all_targ["DESI_TARGET"] & desi_mask[n]) != 0
    
            # Unique assigned fibers where the target is of that class.
            assigned[n] = assign[is_class]["TARGETID"]
            # Unique fibers where that fiber has a reachable target that is of this class
            keep_potential = is_potential & keep_from_all
            potential[n] = all_targ["TARGETID"][keep_potential]

            if n == "MWS_ANY":
                is_class_1b = (assign["MWS_TARGET"] & mask_mws_1b) != 0
                is_potential_1b = (all_targ["MWS_TARGET"] & mask_mws_1b) != 0
        
                # Unique assigned fibers where the target is of that class.
                assigned[f"{n}_1B"] = assign[is_class & is_class_1b]["TARGETID"]
                # Unique fibers where that fiber has a reachable target that is of this class
                potential[f"{n}_1B"] = all_targ["TARGETID"][keep_potential & is_potential_1b]

                # Unique assigned fibers where the target is of that class.
                assigned[f"{n}_1"] = assign[is_class & ~is_class_1b]["TARGETID"]
                # Unique fibers where that fiber has a reachable target that is of this class
                potential[f"{n}_1"] = all_targ["TARGETID"][keep_potential & ~is_potential_1b]

            if n == "BGS_ANY":
                is_subclass = (assign["BGS_TARGET"] & bgs_mask["BGS_FAINT"]) != 0
                is_potential = (all_targ["BGS_TARGET"] & bgs_mask["BGS_FAINT"]) != 0
        
                # Unique assigned fibers where the target is of that class.
                assigned["BGS_FAINT"] = assign[is_subclass]["TARGETID"]
                # Unique fibers where that fiber has a reachable target that is of this class
                keep_potential = is_potential & keep_from_all
                potential["BGS_FAINT"] = all_targ["TARGETID"][keep_potential]

                is_subclass = (assign["BGS_TARGET"] & bgs_mask["BGS_BRIGHT"]) != 0
                is_potential = (all_targ["BGS_TARGET"] & bgs_mask["BGS_BRIGHT"]) != 0
        
                # Unique assigned fibers where the target is of that class.
                assigned["BGS_BRIGHT"] = assign[is_subclass]["TARGETID"]
                # Unique fibers where that fiber has a reachable target that is of this class
                keep_potential = is_potential & keep_from_all
                potential["BGS_BRIGHT"] = all_targ["TARGETID"][keep_potential]

            
    return assigned, potential
    

def get_sky_stats(floc):
    stats = {}
    with fitsio.FITS(floc) as h:
        assign = h["FIBERASSIGN"].read(columns=["TARGETID", "DESI_TARGET", "MWS_TARGET", "FIBER", "FIBERSTATUS", "FA_TYPE"])
    
        all_conds = {}
        all_conds["SKY"] =  (assign["DESI_TARGET"] & desi_mask["SKY"]) != 0
        all_conds["SUPPSKY"] = (assign["DESI_TARGET"] & desi_mask["SUPP_SKY"]) != 0
        all_conds["SKYSTUCK"] = ((assign["FA_TYPE"] & 4) != 0) & ((assign["FIBERSTATUS"] & 2) != 0)#assign["TARGETID"] < 0
    
        all_conds["STD"] = ((assign["FA_TYPE"] & 2) != 0)
    
        # Checking conditions
        petal = np.astype(assign["FIBER"] // 500, int)
        slit = (assign['FIBER'] % 500) // 25
    
        
        met_petal = 0
        met_slit = 0
        num_slits = 0
    
        for k, this_cond in all_conds.items():
            # Handles if an exposure had < 10 petals natively
            petal_counts = np.zeros(len(np.unique(petal)))
            slit_counts = np.zeros((len(petal_counts), 40))
            for p in np.unique(petal):
                this_petal = petal == p
                petal_counts[p] = np.sum(this_petal & this_cond)
    
                # Every petal should have all the slitblocks.
                if "STD" in k: continue # No slit block requirements here.
                for s in range(len(slit_counts)):
                    this_slit = slit == s
                    slit_counts[p, s] = np.sum(this_slit & this_cond)
    
            stats[f"{k}_PETAL"] = petal_counts
            stats[f"{k}_SLIT"] = slit_counts
    return stats

def get_rundate(floc):
    with fitsio.FITS(floc) as h:
        return int(h[0].read_header()["RUNDATE"][:10].replace("-", ""))

# Not currently used in code, but was used to get the number of
# assignments that differ between the two assignments
def get_diff_in_assignments(orig_floc, rerun_floc):
    with fitsio.FITS(orig_floc) as h:
        tbl1 = h["FIBERASSIGN"].read()
    
    with fitsio.FITS(rerun_floc) as h:
        tbl2 = h["FIBERASSIGN"].read()

    # This works because both tables are sorted by fiber already.
    return np.sum(tbl1["TARGETID"] != tbl2["TARGETID"])