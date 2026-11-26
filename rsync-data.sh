#/bin/sh \

host=$1; shift
if [ "$host" == "" ]; then
	echo "Usage: $0 host" >&2
	exit 1
fi

dir="$(dirname -- "$( readlink -f -- "$0"; )";)"
echo "Copying results from $host to $dir/data"

rsync \
	-rL \
	--progress \
	--include="meta/" \
	--include="meta/*/" \
	--include="meta/*/***" \
	--include="results/"\
	--include="meta/origins*.bed"\
	--include="growthrates*.tab" \
	--include="results/*/"\
	--include="*.stats" \
	--include="*.mappability.bed" \
	--include="*.abd.w1000bp.gz" \
	--include="*.velogp*.abd.gz" \
	--include="*.velogp*.vt.gz" \
	--include="*.velogp*.vx.gz" \
	--include="*.truth.vt.gz" \
	--include="*.truth.vx.gz" \
	--include="*.velogp*.pkl" \
	--include="*.velogp*.log" \
	--include="*.velomix*.abd.gz" \
	--include="*.velomix*.vt.gz" \
	--include="*.velomix*.vx.gz" \
	--include="*.velomix*.p.gz" \
	--include="*.velomix*.pkl" \
	--include="*.velomix*.log" \
	--include="*.genecounts.*" \
	--exclude="*" \
	"$host:/bucket/PigolottiU/florian-pflug/EctopicOrigin/" \
	"$dir/data/"

rsync \
	-rL \
	--progress \
	--include="results/"\
	--include="*.stats" \
	--include="*.mappability.bed" \
	--include="*.abd.w1000bp.gz" \
	--include="*.velogp*.abd.gz" \
	--include="*.velogp*.vt.gz" \
	--include="*.velogp*.vx.gz" \
	--include="*.velogp*.log" \
	--include="*.genecounts.*" \
	--exclude="*" \
	"$host:/bucket/PigolottiU/florian-pflug/Deepak/results/" \
	"$dir/data/results/DB_2022/"

rsync \
	-rL \
	--progress \
	--include="meta/"\
	--include="growthrates.tab" \
	--exclude="*" \
	"$host:/bucket/PigolottiU/florian-pflug/Deepak/meta/" \
	"$dir/data/meta/DB_2022/"

rsync \
	-rL \
	--progress \
	--include="results/"\
	--include="results/*/"\
	--include="*.velogp*.pdf" \
	--exclude="*" \
	"$host:/bucket/PigolottiU/florian-pflug/EctopicOrigin/" \
	"$dir/plots/velogp/"
