# Module loading for the job scripts:  source hpc/modules.sh; emsphinx_load_modules "gcc/11.5 cuda/12.2.0 hdf5/1.10.2"
#
# A batch job inherits the module setup (MODULEPATH, loaded modules) of the shell it was
# submitted from. On some clusters that hides modules that only exist on the compute nodes,
# and Lmod then reports "module(s) exist but cannot be loaded as requested". In that case:
#   1. load the modules one by one, each after the prerequisites "module spider" lists for it;
#   2. then re-initialise modules the way a fresh login on this node would, and try again;
#   3. if all fails, print what is needed to sort it out (MODULEPATH, module list, module spider).

emsphinx_load_modules() {
	local mods="$1" opts=""
	[[ $- == *e* ]] && opts+="e"
	[[ $- == *u* ]] && opts+="u"
	set +eu  # Lmod's shell code is not safe under set -e / set -u
	echo "node: $(hostname), partition: ${SLURM_JOB_PARTITION:-none}, modules: $mods"
	if _emsphinx_try_modules "$mods"; then _emsphinx_restore "$opts"; return 0; fi
	echo "modules didn't load in the inherited environment, re-initialising modules on $(hostname)"
	_emsphinx_reinit_modules
	if _emsphinx_try_modules "$mods"; then _emsphinx_restore "$opts"; return 0; fi
	echo "error: could not load the modules '$mods' on $(hostname)"
	echo "MODULEPATH=$MODULEPATH"
	module list 2>&1
	local m
	for m in $mods; do module spider "$m" 2>&1; done
	_emsphinx_restore "$opts"
	return 1
}

_emsphinx_restore() {
	[[ -n $1 ]] && set -"$1"
	return 0
}

# all at once, else one by one with the prerequisites module spider names
_emsphinx_try_modules() {
	module load $1 > /dev/null 2>&1 && return 0
	local m line ok
	for m in $1; do
		module load "$m" > /dev/null 2>&1 && continue
		ok=0
		# lines after 'You will need to load all module(s) on any one of the lines below ...'
		while read -r line; do
			[[ -n "$line" ]] || continue
			if module load $line "$m" > /dev/null 2>&1; then
				echo "loaded $m after its prerequisites: $line"
				ok=1
				break
			fi
		done < <(module spider "$m" 2>&1 | awk '/need to load/ {f = 1; next} f && /^[[:space:]]*$/ {if (n) exit; next} f {n = 1; print}')
		[[ $ok == 1 ]] || return 1
	done
	module list 2>&1
	return 0
}

# forget the module state inherited from the submitting shell and set modules up as a login would
_emsphinx_reinit_modules() {
	local v
	for v in $(compgen -v | grep -E '^(_ModuleTable.*|__LMOD_REF_COUNT.*|_LMFILES_|LOADEDMODULES|MODULEPATH|__Init_Default_Modules|LMOD_SYSTEM_DEFAULT_MODULES)$'); do
		unset "$v"
	done
	[[ -r /etc/profile ]] && source /etc/profile > /dev/null 2>&1
	if ! type module > /dev/null 2>&1; then
		for v in /etc/profile.d/z00_lmod.sh /etc/profile.d/lmod.sh /usr/share/lmod/lmod/init/bash /etc/profile.d/modules.sh; do
			[[ -r $v ]] && { source "$v" > /dev/null 2>&1; break; }
		done
	fi
	echo "MODULEPATH is now: $MODULEPATH"
}
