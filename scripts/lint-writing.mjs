import fs from 'node:fs/promises';
import path from 'node:path';
import { pathToFileURL } from 'node:url';

const rules = [
  ['generic-opener', /\b(in un mondo in continua evoluzione|nell['’]era digitale|in today's (?:fast-paced|ever-changing) world|in an increasingly (?:digital|connected) world)\b/giu],
  ['stock-profundity', /\b(at its core|what really matters|the heart of the matter|una lente attraverso cui|il vero segreto)\b/giu],
  ['chatbot-residue', /\b(i hope this helps|let that sink in|let me know if you|spero che questo (?:ti|vi) sia utile)\b/giu],
  ['inflated-language', /\b(game.changer|paradigm shift|stands as a testament|cambiamento epocale|rivoluzionare il panorama)\b/giu],
  ['contrast-review', /\b(?:non (?:è|sono|si tratta) (?:solo |soltanto )?[^.!?;]{1,90},?\s+ma\b|(?:it['’]s|it is|this is) not (?:just |only |merely )?[^.!?;]{1,90}[,;]?\s+but\b)/giu],
  ['em-dash', /—|\s--\s/gu],
];
export function lint(text) {
  const lines = text.split(/\r?\n/);
  const warnings = [];
  let frontmatter = lines[0]?.trim() === '---', fence = null;
  for (let i=0; i<lines.length; i++) {
    const raw=lines[i];
    if(frontmatter){ if(i>0 && raw.trim()==='---') frontmatter=false; continue; }
    const mark=raw.match(/^\s{0,3}(`{3,}|~{3,})/);
    if(mark){if(!fence)fence=mark[1];else if(mark[1][0]===fence[0]&&mark[1].length>=fence.length)fence=null;continue;}
    if(fence||/^\s*(>|!\[|\|)/.test(raw))continue;
    const prose=raw.replace(/![[^\]]*\]\([^)]*\)/g,'').replace(/\[([^\]]+)\]\([^)]*\)/g,'$1').replace(/`+[^`]+`+/g,'').replace(/https?:\/\/[^\s)]+/g,'');
    for(const [rule,re] of rules){for(const match of prose.matchAll(re))warnings.push({line:i+1,rule,excerpt:match[0].trim().slice(0,120)});}
    if((prose.match(/\*\*[^*]+\*\*/g)||[]).length>=4)warnings.push({line:i+1,rule:'dense-bold',excerpt:'Review emphasis'});
  }
  return warnings;
}
async function main(){
  const args=process.argv.slice(2);
  const dir='src/content/blog';
  const files=args.length?args:(await fs.readdir(dir)).filter(n=>/\.mdx?$/.test(n)).map(n=>path.join(dir,n));
  let count=0;
  for(const file of files){
    const warnings=lint(await fs.readFile(file,'utf8'));
    for(const w of warnings){count++; const msg=w.rule+': '+w.excerpt; if(process.env.GITHUB_ACTIONS){const esc=s=>s.replace(/%/g,'%25').replace(/\r/g,'%0D').replace(/\n/g,'%0A');const prop=s=>esc(s).replace(/:/g,'%3A').replace(/,/g,'%2C');console.log('::warning file='+prop(file)+',line='+w.line+'::'+esc(msg));}else console.log(file+':'+w.line+' '+msg);}
  }
  console.log('Editorial review: '+files.length+' file(s), '+count+' advisory warning(s). No authorship inference.');
}
if(process.argv[1] && import.meta.url===pathToFileURL(path.resolve(process.argv[1])).href)main().catch(e=>{console.error(e);process.exitCode=1;});
