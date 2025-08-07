function varargout = readRawOni(ffn)
%readrawOCTfile -read a single raw (uncompressed) OCT file from disk
%
% [hdr, dta]=readrawOCTfile(ffn) will open the specified raw OCT file (via full
%   path ffn) and proceeds to read it into Matlab. The function returns the
%   struct hdr, which contains header information and struct dta, which holds the
%   actual recordings in fields with names given by hdr.varname
%
% hdr = readrawOCTfile(ffn) will only read and return the header
%   information for the file.
%
%   Note: No error checks are included (e.g. file existence)
%
%
%

[hdr.pathname, filename, ext]=fileparts(ffn);
hdr.filename = [filename ext];

fp = fopen(ffn, 'r', 'n', 'US-ASCII'); %open file for reading

%skip read of file name, assumed to be same as ffn
nlen = fread(fp,1,'int');
fseek(fp,1+nlen,0);

%read frame number
tmp = local_readline(fp);
hdr.nFrame = local_makenum(tmp);

%read number of data arrays
tmp = local_readline(fp);
hdr.nArrays = local_makenum(tmp);

for ii = 1:hdr.nArrays
    hdr.varname{ii} = local_makestr(local_readline(fp));
    hdr.nOffset(ii) = local_makenum(local_readline(fp));
    hdr.nNumberLines(ii) = local_makenum(local_readline(fp));
    hdr.nNumberPoints(ii) = local_makenum(local_readline(fp));
    hdr.datatype{ii} = local_makestr(local_readline(fp));
end
varargout{1}=hdr;

if nargout>1
   %also read the data
   [~] = local_makestr(local_readline(fp));
   varargout{2}=local_getdata(fp, hdr);
end

fclose(fp); %close the file

%==== LOCALS ===============================
function out = local_readline(fp)
%read next line from file

nlen = fread(fp,1,'int');
fseek(fp,1,0);
out = fread(fp,[1 nlen],'*char');

%-------------------------------------------
function out=local_makenum(in)
%convert read line to numeric value

istr = strfind(in,'=')+1;
istp = numel(in);
if in(end)==';', istp = istp-1; end
out = str2double(in(istr:istp));

%-------------------------------------------
function out=local_makestr(in)
%convert read line to string value

istr = strfind(in,'=')+2;
istp = numel(in)-1;
if in(end)==';', istp = istp-1; end
out = ['' in(istr:istp) ''];

%-------------------------------------------
function out = local_getdata(fp, hdr)
%read the data from file

for ii = 1:hdr.nArrays
    out.(hdr.varname{ii}) = fread(fp, [hdr.nNumberPoints(ii) hdr.nNumberLines(ii)],['*' hdr.datatype{ii}]);
end
