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
	--include="results/"\
	--include="meta/***"\
	--include="growthrates.tab" \
	--include="results/*/"\
	--include="*.velogp*.abd.gz" \
	--include="*.velogp*.vt.gz" \
	--include="*.velogp*.vx.gz" \
	--include="*.velogp*.log" \
	--include="*.velogp*.pdf" \
	--exclude="*" \
	"$host:/bucket/PigolottiU/florian-pflug/EctopicOrigin/" \
	"$dir/data/"
